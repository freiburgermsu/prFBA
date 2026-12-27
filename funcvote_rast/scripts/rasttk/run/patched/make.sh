#!/bin/bash
# make.sh: writes the four changed programs of kbase/rast_base:1.9.1 into this folder, from the image's own files, and prints every difference.
# Why: each of them can lose function names and still report success, so a pack would be marked done without them.
#  kmer_search.pl              runs "kmer_guts | km_process_hits_to_regions | km_pick_best_hit_in_peg" and looked at the last program only; its own error code 256 also became 0
#  km_pick_best_hit_in_peg.pl  did not notice when its result could not be written (temp folder full)
#  GenomeTypeObject.pm         did not notice when the protein file for kmer_guts could not be written (temp folder full)
#  Kmers.pm                    (kmer_v1 service) left a protein without a name when the name could not be read from FRI.db
H=$(dirname "$(readlink -f "$0")"); [ -s "$H/make.sh" ] && cd "$H" && mkdir image || { echo "not in my own folder, or image/ exists already: look first"; exit 1; }; D=/kb/deployment
${RASTTK_ROOT:?}/bin/pod --cgroup-manager=cgroupfs run --rm --pull=never --network none --entrypoint /bin/bash -v $PWD/image:/o docker.io/kbase/rast_base:1.9.1 -c "cp $D/plbin/kmer_search.pl $D/plbin/km_pick_best_hit_in_peg.pl $D/lib/GenomeTypeObject.pm $D/lib/Kmers.pm /o/" || exit 1
change() { sed "$2" image/$1 > image/$1.new; echo "== $1"; diff image/$1 image/$1.new; [ "$(diff image/$1 image/$1.new | grep -c '^>')" = 1 ] || { echo "expected exactly one new line in $1"; exit 1; }; mv image/$1.new $1; }
change kmer_search.pl 's/^my \$rc = system(\$command);$/my $rc = system("bash","-c","set -o pipefail; $command");  $rc = $rc >> 8 || $rc;/'
change km_pick_best_hit_in_peg.pl '$a close(STDOUT) or die "cannot write the result: $!\\n";'
change GenomeTypeObject.pm '/^sub extract_protein_sequences_to_temp_file/,/^}/s/^    close(\$fh);$/    close($fh) or die "cannot write $fn: $!\\n";/'
change Kmers.pm '/^sub assign_functions_to_prot_set {/,/^}/s/warn "No function found for \$nonoverlapFRI\\n";/die "No function found for $nonoverlapFRI\\n";/'
rm -r image
