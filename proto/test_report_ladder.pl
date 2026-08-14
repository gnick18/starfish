#!/usr/bin/env perl
# Unit test for relocate's two reporting ladders: Captain_verdict and Unpowered_reason.
#
# WHY THIS EXISTS AND WHY A FIXTURE RUN IS NOT ENOUGH. The claim these ladders make is that EVERY
# captain lands in exactly one bucket and EVERY unscorable row names a cause. proto/mini exercises
# 7 of the 9 elementCall names and 3 of the 7 reasons; proto/syn3 exercises fewer. A fixture can
# therefore be green while a name that never turned up in it falls through -- which is exactly the
# bug this file was written alongside: Print_absent assigned a verdict for 4 of the 9 names, so
# captains whose every row was ONE_SIDED / PARTIAL_COPY / CAPTAIN_ONLY / OVERLONG landed in NO
# bucket while the header printed the full captain count. On proto/mini that was 35 bucketed under
# a heading of 38; on proto/syn3 SPLIT_JUMP it was 1 under a heading of 2.
#
# So drive the ladders directly, over the COMPLETE vocabulary, rather than over whatever a fixture
# happens to contain.
#
#   perl proto/test_report_ladder.pl        # exit 0 = pass
use warnings;
use strict;
use FindBin;
use lib "$FindBin::RealBin/../lib";

# main/relocate is a script, not a module, so there is nothing to `use`. Read it, cut the main:{}
# block out so nothing runs on load, and eval the rest for its sub definitions.
my $path = "$FindBin::RealBin/../main/relocate";
my $src = do { local (@ARGV, $/) = ($path); <> };
my @l = split /^/, $src;
my ($s) = grep { $l[$_] =~ /^main: \{/ } 0 .. $#l;
my ($e) = grep { defined $s && $_ > $s && $l[$_] =~ /^\}\s*$/ } 0 .. $#l;
die "could not locate the main:{} block in $path\n" if (!defined $s || !defined $e);
splice(@l, $s, $e - $s + 1);
my $body = join('', @l);
$body =~ s/^#!.*\n//;
eval $body;
die "could not load $path: $@" if $@;

my $fail = 0;
sub is {
	my ($got, $want, $what) = @_;
	my $o = (defined $got) ? $got : '<undef>';
	if ($o eq $want) { print "  PASS  $what -> $o\n" }
	else { print "  FAIL  $what -> $o (want $want)\n"; $fail++ }
}

# EVERY elementCall relocate can emit. The siteCall chain supplies the first six; the last three
# are the post-tier downgrades applied in Call_breakpoints. Add a name there, add it here.
my @VOCAB = (
	['DIFFERENT_SITE',      'RELOCATED'],
	['DIFFERENT_SITE_WEAK', 'RELOCATED'],
	['SAME_SITE',           'FOUND_SAME_SITE'],
	['CO_LINEAR',           'FOUND_SAME_SITE'],
	['ONE_SIDED',           'ONE_SIDED_ONLY'],
	['UNSCORABLE',          'NOT_TESTED'],
	['PARTIAL_COPY',        'DIFFERENT_SITE_NOT_ELEMENT'],
	['CAPTAIN_ONLY',        'DIFFERENT_SITE_NOT_ELEMENT'],
	['OVERLONG',            'DIFFERENT_SITE_NOT_ELEMENT'],
);
print "A. every elementCall, on its own, reaches a NAMED bucket\n";
foreach my $v (@VOCAB) {
	my ($call, $want) = @{$v};
	is(Captain_verdict({ tally => { $call => 1 }, tested => ($call eq 'UNSCORABLE') ? 0 : 1 }),
	   $want, "a captain whose every row is $call");
}

print "\nB. a captain no comparison ever reached\n";
is(Captain_verdict({ tally => {}, tested => 0 }), 'NOT_TESTED', "no rows at all");

print "\nC. mixtures follow the documented precedence, and the top two ranks are UNMOVED\n";
is(Captain_verdict({tally=>{DIFFERENT_SITE=>1, SAME_SITE=>3, PARTIAL_COPY=>2}, tested=>1}),
   'RELOCATED', "DIFFERENT_SITE outranks SAME_SITE and PARTIAL_COPY");
# this one pins the no-regression property: pre-fix, a captain with any SAME_SITE row was
# FOUND_SAME_SITE regardless of what else it carried, and it still is
is(Captain_verdict({tally=>{SAME_SITE=>1, ONE_SIDED=>5, CAPTAIN_ONLY=>9}, tested=>1}),
   'FOUND_SAME_SITE', "SAME_SITE outranks ONE_SIDED and CAPTAIN_ONLY (pre-fix answer preserved)");
is(Captain_verdict({tally=>{ONE_SIDED=>1, OVERLONG=>4}, tested=>1}),
   'ONE_SIDED_ONLY', "ONE_SIDED outranks OVERLONG");
is(Captain_verdict({tally=>{UNSCORABLE=>7, CO_LINEAR=>1}, tested=>1}),
   'FOUND_SAME_SITE', "one scorable row outranks any number of UNSCORABLE ones");

print "\nD. the tripwire fires for an elementCall the ladder has never heard of\n";
is(Captain_verdict({tally=>{SOME_FUTURE_CALL=>1}, tested=>1}), 'UNCLASSIFIED',
   "a new elementCall announces itself instead of silently leaking out of the buckets");

print "\nE. every warnings string an UNSCORABLE row can carry is classified\n";
my @W = (
	['L:contig_edge_fragmented_assembly',
	 'target assembly too fragmented to hold element+flank'],
	['R:truncated_by_assembly_join(4_chunks_continue)',
	 'element continues on another contig; no hop was licensed'],
	['L:assembly_gap',
	 'source sequence is a run of Ns here'],
	['R:contig_edge',
	 'ran off the target contig before reaching a flank'],
	# the two that used to fall through as 'unclassified'
	['L:flank_window_truncated(812bp_of_20000bp),both_sides_unresolved',
	 'neither side resolved: too little source contig left to run the flank test, and no break on the other side'],
	['R:flank_window_truncated(31bp_of_20000bp)',
	 'the source contig ended inside the flank window, so the flank test had nothing to test'],
	# ORDER MATTERS: a contig that ran out outranks a truncated window on the other side, because
	# the contig edge is why the row is unscorable and --flankwin is not the knob to reach for
	['L:flank_window_truncated(90bp_of_20000bp),R:contig_edge',
	 'ran off the target contig before reaching a flank'],
);
foreach my $w (@W) { is(Unpowered_reason($w->[0]), $w->[1], "warnings=$w->[0]") }
is(Unpowered_reason('.'), 'unclassified', "a row with no warnings still gets a label, not undef");

# ---------------------------------------------------------------------------------------------
# CONSENSUS_BOUNDARY -- the case NO FIXTURE REACHES.
#
# Print_bed was verified byte-identical after Consensus_boundary was extracted, and that check
# could NOT have failed: across all 143 proto/**/*.relocate.stats every captain casts exactly ONE
# vote, so the count comparator and both tie-breaks are never executed. An adversarial review
# proved it by inverting the comparator so the LEAST-supported boundary wins -- the .bed, .stats,
# .captains.tsv, .captains.json and .absent all stayed byte-identical on both fixtures. "Moved out
# verbatim, verified by cmp" was therefore established only for the degenerate n=1 case.
#
# These probes exercise what the fixtures cannot: a real vote count, and both tie-breaks. Note the
# tie-break is ASYMMETRIC BY DESIGN -- L takes the LOWEST coordinate ($a <=> $b) and R the HIGHEST
# ($b <=> $a) -- so a tie WIDENS the element rather than narrowing it. That is the conservative
# direction for a boundary claim and it was previously undocumented.
{
	my $r1 = { votesL => {1000 => 3, 900 => 1}, votesR => {2000 => 3, 2100 => 1} };
	my ($b, $e, $sup) = Consensus_boundary($r1);
	is($b,   1000, 'consensus L takes the most-supported breakpoint, not the lowest');
	is($e,   2000, 'consensus R takes the most-supported breakpoint, not the highest');
	is($sup, 3,    'support is the winning L vote count');

	# ties: equal support on both sides. L must widen left, R must widen right.
	my $r2 = { votesL => {1000 => 2, 900 => 2}, votesR => {2000 => 2, 2100 => 2} };
	my ($b2, $e2) = Consensus_boundary($r2);
	is($b2, 900,  'L tie-break takes the LOWER coordinate (a tie widens the element)');
	is($e2, 2100, 'R tie-break takes the HIGHER coordinate (a tie widens the element)');

	my ($b3, $e3, $s3) = Consensus_boundary({ votesL => {}, votesR => {} });
	is($s3, 0, 'no votes yields zero support rather than a bogus boundary');
}

print "\n", ($fail ? "$fail FAILURE(S)\n" : "ALL LADDER CHECKS PASSED\n");
exit($fail ? 1 : 0);
