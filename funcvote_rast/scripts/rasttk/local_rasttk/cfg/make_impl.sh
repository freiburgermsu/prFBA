#!/bin/bash
# make_impl.sh [original]: writes GenomeAnnotationImpl.patched.pm into this folder and prints the difference.
# It is the image's own module with one change: with annotate_null_only, the kmer_v1 step names only genes that have no name yet,
# as in the SEED server's default workflow. The image's 2020 build ignores that setting, so it also renames genes that are called "hypothetical protein".
# Without an argument the original is read from kbase/rast_base:1.9.1.
A=${1:+$(readlink -f "$1")}; cd "$(dirname "$(readlink -f "$0")")" || exit 1; N=GenomeAnnotationImpl; O=${A:-$N.image.pm}
[ -n "$A" ] || ${RASTTK_ROOT:?}/bin/pod --cgroup-manager=cgroupfs run --rm --pull=never --network none --entrypoint /bin/cat docker.io/kbase/rast_base:1.9.1 /kb/deployment/lib/Bio/KBase/GenomeAnnotation/$N.pm > $O || exit 1
perl -pe '$in=1 if /#BEGIN annotate_proteins_kmer_v1/; $in=0 if /#END annotate_proteins_kmer_v1/;
  if ($in && s/^\tif \(\$params->\{annotate_hypothetical_only\}\)$/\telsif (\$params->{annotate_hypothetical_only})/) {
    $_ = "\tif (\$params->{annotate_null_only})\t# local change 2026-12-22: kmer_v1 only on blank functions, as in the default workflow\n\t{\n\t    next if \$feature->{function} ne \x27\x27;\n\t}\n$_" }' "$O" > $N.patched.pm
diff "$O" $N.patched.pm; [ "$(diff "$O" $N.patched.pm | grep -c '^>')" = 5 ] || { echo "expected exactly five new lines"; exit 1; }
[ -n "$A" ] || rm $O
sha256sum $N.patched.pm
