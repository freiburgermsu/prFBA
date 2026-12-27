#!/usr/bin/env perl
# reduce.pl <input gto> <output gto>  (inside the container): one line per protein: sha256, function, stage, hits. In input order.
# Dies unless both stages ran and every protein sent came back exactly once with the same sequence, and if the names cannot be right (see the end).
use strict; use JSON::XS; binmode STDOUT,":utf8";
# One name in the old k-mer set (Release70: "MptB, dihydroneopterin 2',3'-cyclic phosphate phosphodiesterase") has two Windows quotes (byte 0x92),
# which is not valid UTF-8: they become plain apostrophes. Any other invalid byte still stops the pack.
sub load { open(my $f,"<",$_[0]) or die "$_[0]: $!"; local $/; my $x=<$f>; my $d=eval { decode_json($x) }; return $d if $d; $x=~tr/\x91\x92/''/; decode_json($x) }
my ($in,$out)=map { load($_) } @ARGV; my %ran=map { $_->{tool_name}=>1 } @{$out->{analysis_events}||[]};
$ran{$_} or die "stage did not run: $_\n" for qw(kmer_search KmerAnnotationByFigfam);
my %n; my %r; for my $f (@{$out->{features}}) { die "came back twice: $f->{id}\n" if $r{$f->{id}}; $r{$f->{id}}=$f }
for my $f (@{$in->{features}}) {
  my $o=delete $r{$f->{id}} or die "lost or sent twice: $f->{id}\n"; die "sequence changed: $f->{id}\n" if $o->{protein_translation} ne $f->{protein_translation};
  my $fn=$o->{function}; $fn="" unless defined $fn; $fn=~s/\s+/ /g; my $st="";
  if ($fn ne "") { my $a=$o->{annotations}||[]; ($st=$a->[-1][1]||"")=~s/^annotate_proteins_//; die "function without a stage: $f->{id}\n" unless $st; $n{$st}++ }
  print join("\t",$f->{id},$fn,$st,$fn eq "" ? "" : $o->{quality}{hit_count}),"\n";
}
die "extra proteins came back\n" if %r;
# Names that cannot be right: the old k-mer set (kmer_v1) only fills what kmer_v2 left blank, so without kmer_v2 it names most proteins itself (57 to 70% of a pack in the tests).
# Seen in 239 healthy packs: kmer_v2 names 8.6 to 88% of the proteins, kmer_v1 0.5 to 5.6%, and at most 12% of the names are from kmer_v1 (33% in the oddest single genome).
my $n=@{$in->{features}}; my ($v2,$v1)=map { $n{$_}||0 } qw(kmer_v2 kmer_v1);
die "implausible: $v2 names from kmer_v2 and $v1 from kmer_v1 for $n proteins\n" if $n>=500 && !$v2 || $n>=10000 && !$v1 || $n>=1000 && $v1>0.2*$n || $v1+$v2>=100 && $v1>$v2;
close(STDOUT) or die "cannot write the result: $!\n";
