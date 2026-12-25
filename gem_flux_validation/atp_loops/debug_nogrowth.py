#!/usr/bin/env python
"""Why does a rebuilt model not grow although the gapfiller returned a solution? Rebuilds one unit
under arm A1 and logs each stage of the gapfilling solution (reactions, and whether the gapfill
database restricted to them still grows)."""
import os, sys, json
os.environ.setdefault('ATPL_ARM', 'A1')
import arm_build as A, gf_core as G, p10k_build as B
u = sys.argv[1]; HERE = os.path.dirname(os.path.abspath(__file__))
def main():
    G.check_pins()
    from modelseedpy import MSGapfill
    from modelseedpy.fbapkg.gapfillingpkg import GapfillingPkg as P
    st = []
    def snap(self, sol, tag):
        st.append((tag, None if sol is None else {k: dict(sol.get(k) or {}) for k in ('new', 'reversed')}))
    o1, o2 = P.compute_gapfilled_solution, P.run_test_conditions
    def c1(self, *a, **k):
        s = o1(self, *a, **k); snap(self, s, 'compute:' + str(self.model.solver.status)); return s
    from modelseedpy.core.msmodelutl import MSModelUtil
    oe = MSModelUtil.reaction_expansion_test
    def ce(self, rl, cl, *a, **k):
        if 30 < len(rl) < 500:   # the finished solution's re-test: value of every ATP test
            with self.model:
                for c in cl:
                    self.apply_test_condition(dict(c, change=True)); v = self.model.slim_optimize()
                    st.append(('test %s obj %s limit %s max=%s value %s' % (c['media'].id, c['objective'], c['threshold'], c['is_max_threshold'], v), None))
        f = oe(self, rl, cl, *a, **k)
        st.append(('expansion_test offered %d blocked %s' % (len(rl), None if f is None else [x[0].id + x[1] for x in f][:5]), None)); return f
    MSModelUtil.reaction_expansion_test = ce
    def c2(self, *a, **k):
        s = o2(self, *a, **k); snap(self, s, 'tested'); return s
    P.compute_gapfilled_solution, P.run_test_conditions = c1, c2
    units = json.load(open(os.path.join(B.OUT, 'units_truth.json')))
    os.makedirs(os.path.join(HERE, 'data', 'debug'), exist_ok=True)
    print(B.build_unit((u, units[u], os.path.join(HERE, 'data', 'debug'))))
    json.dump(st, open(f'data/debug_{u}.json', 'w'), indent=1)
    for t, s in st:
        print(t, None if s is None else (len(s['new']), len(s['reversed']), {x: x[:8] in str(s) for x in ('rxn00800', 'rxn03136', 'rxn00952')}, s['reversed']))
if __name__ == '__main__': main()
