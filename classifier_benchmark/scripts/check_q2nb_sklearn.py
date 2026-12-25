#!/usr/bin/env python
"""check_q2nb_sklearn.py: the GPU q2-NB port (gpu_classify.Q2NB) against scikit-learn + QIIME 2.

scikit-learn's MultinomialNB(alpha=0.001, fit_prior=False) is given the class feature counts
(feature_count_ = Y^T X, what partial_fit accumulates; built here with scipy) and computes its own
feature_log_prob_ and predict_proba; the call and confidence then come from QIIME 2's
_predict_chunk_with_conf (q2-feature-classifier _skl.py, BSD-3, copied below unchanged in logic).
Compares the q2 label and confidence with the GPU include run for a random subset of queries.
Usage: check_q2nb_sklearn.py INPUTS GPU_OUT PANEL N
"""
import os
import sys

import numpy as np
import scipy.sparse as sp
from sklearn.feature_extraction.text import HashingVectorizer
from sklearn.naive_bayes import MultinomialNB
from sklearn.pipeline import Pipeline

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bench_common as BC  # noqa: E402


class _TaxonNode:  # q2-feature-classifier _skl._TaxonNode
    def __init__(self, name, offset_index):
        self.name, self.offset_index, self.children, self._n = name, offset_index, {}, None

    @classmethod
    def create_tree(cls, classes, separator):
        assert all(a <= b for a, b in zip(classes, classes[1:]))
        root = cls("Unassigned", 0)
        for i, label in enumerate(classes):
            node = root
            for name in label.split(separator):
                if name not in node.children:
                    node.children[name] = cls(name, i)
                node = node.children[name]
        return root

    @property
    def num_leaf_nodes(self):
        if self._n is None:
            self._n = 1 if not self.children else sum(c.num_leaf_nodes for c in self.children.values())
        return self._n

    @property
    def range(self):
        return range(self.offset_index, self.offset_index + self.num_leaf_nodes)


def predict_with_conf(pipeline, separator, confidence, seq_ids, X):  # q2 _predict_chunk_with_conf
    prob_pos = pipeline.predict_proba(X)
    y = pipeline.classes_[prob_pos.argmax(axis=1)]
    tree = _TaxonNode.create_tree(list(pipeline.classes_), separator)
    out = []
    for seq_id, taxon, class_probs in zip(seq_ids, y, prob_pos):
        acc, cum, result, cur = 0.0, 0.0, [], tree
        for rank in taxon.split(separator):
            cur = cur.children[rank]
            cum = class_probs[cur.range].sum()
            if cum < confidence:
                break
            acc = cum
            result.append(rank)
        out.append((seq_id, "Unassigned", 1.0 - cum) if not result else (seq_id, separator.join(result), acc))
    return out


def main():
    inputs, gout, panel, n = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    refs = BC.Refs(inputs)
    Q = BC.Queries(inputs, panel)
    X = sp.load_npz(os.path.join(inputs, "ref_hash7.npz")).tocsr()
    rows = np.repeat(np.arange(X.shape[0], dtype=np.int64), np.diff(X.indptr))
    flat = refs.leaf_of_ref.astype(np.int64)[rows] * X.shape[1] + X.indices
    nb = MultinomialNB(alpha=0.001, fit_prior=False)
    nb.classes_ = np.array(refs.leaf_labels, dtype=object)
    # feature_count_ = Y^T X (what partial_fit accumulates), as one weighted bincount
    nb.feature_count_ = np.bincount(flat, weights=X.data, minlength=refs.L * X.shape[1]).reshape(refs.L, -1)
    del rows, flat
    nb.class_count_ = np.bincount(refs.leaf_of_ref, minlength=refs.L).astype(np.float64)
    nb.n_features_in_ = X.shape[1]
    nb._update_feature_log_prob(nb.alpha)
    nb._update_class_log_prior()
    hv = HashingVectorizer(analyzer="char_wb", n_features=8192, ngram_range=(7, 7), alternate_sign=False)
    pipe = Pipeline([("feat_ext", hv), ("classify", nb)])
    rng = np.random.default_rng(7)
    idx = np.sort(rng.choice(Q.n, size=min(n, Q.n), replace=False))
    res = predict_with_conf(pipe, ";", 0.7, [Q.key[i] for i in idx], [Q.seq[i] for i in idx])
    g = np.load(os.path.join(gout, f"q2nb_{panel}_include.npz"))
    gkey = {k: j for j, k in enumerate(g["keys"])}
    same_lab = 0
    dconf = []
    bad = []
    for (k, lab, cf), i in zip(res, idx):
        j = gkey[k]
        lf, conf = int(g["leaf"][j]), g["conf"][j]
        depth = int((conf >= 0.7).cumprod().sum()) if lf >= 0 else 0
        glab = ";".join(refs.leaf_labels[lf].split(";")[:depth]) if depth else "Unassigned"
        gcf = float(conf[depth - 1]) if depth else 1.0 - float(conf[0])
        if glab == lab:
            same_lab += 1
            dconf.append(abs(gcf - cf))
        else:
            bad.append((k, lab, cf, glab, gcf))
    print(f"{panel}: {same_lab}/{len(res)} identical q2 labels at confidence 0.7; "
          f"max |conf diff| on those {max(dconf) if dconf else 0:.2e}")
    for b in bad[:10]:
        print("  differs:", b)


if __name__ == "__main__":
    main()
