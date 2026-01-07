#!/usr/bin/env perl
use strict;
use warnings;
use Test::More;

# Load the module
use_ok('Oligo::Match');

# --- Constructor tests ---

subtest 'Constructor basics' => sub {
    my $oligo = Oligo::Match->new("ATTACA");
    isa_ok($oligo, 'Oligo::Match');
    is($oligo->sequence, 'ATTACA', 'sequence accessor works');
    is($oligo->size, 6, 'oligo_length accessor works');
};

subtest 'Constructor normalizes case' => sub {
    my $oligo = Oligo::Match->new("attaca");
    is($oligo->sequence, 'ATTACA', 'lowercase converted to uppercase');
};

subtest 'Constructor validates sequence' => sub {
    eval { Oligo::Match->new("ATTXCA") };
    like($@, qr/Invalid character/, 'dies on invalid character');
    
    eval { Oligo::Match->new() };
    like($@, qr/No sequence/, 'dies when no sequence provided');
};

subtest 'IUPAC degenerate bases accepted' => sub {
    my $oligo = Oligo::Match->new("AGWSNNNAAT");
    is($oligo->sequence, 'AGWSNNNAAT', 'degenerate sequence accepted');
    is($oligo->size, 10, 'correct length for degenerate oligo');
};

# --- Exact matching tests ---

subtest 'Exact match - simple' => sub {
    my $oligo = Oligo::Match->new("ATTACA");
    my $target = "GGATTACAGG";
    
    my $hits = $oligo->match($target, max_mismatches => 0);
    is(scalar @$hits, 1, 'found one exact match');
    is($hits->[0]{pos}, 2, 'correct position (0-based)');
    is($hits->[0]{mismatches}, 0, 'zero mismatches');
    is($hits->[0]{identity}, '100.0', '100% identity');
};

subtest 'Exact match - multiple hits' => sub {
    my $oligo = Oligo::Match->new("ATG");
    my $target = "ATGATGATG";
    
    my $hits = $oligo->match($target, max_mismatches => 0);
    is(scalar @$hits, 3, 'found three matches');
    is($hits->[0]{pos}, 0, 'first at position 0');
    is($hits->[1]{pos}, 3, 'second at position 3');
    is($hits->[2]{pos}, 6, 'third at position 6');
};

subtest 'No match found' => sub {
    my $oligo = Oligo::Match->new("CCCC");
    my $target = "AAAAAAAAAA";
    
    my $hits = $oligo->match($target, max_mismatches => 0);
    is(scalar @$hits, 0, 'no matches returned');
};

# --- IUPAC degenerate matching tests ---

subtest 'IUPAC - N matches any base' => sub {
    my $oligo = Oligo::Match->new("ANNG");
    my $target = "AATG";
    
    my $hits = $oligo->match($target, max_mismatches => 0);
    is(scalar @$hits, 1, 'N matches any base');
};


subtest 'IUPAC - R matches purines' => sub {
    my $oligo = Oligo::Match->new("RRR");
    my $target = "AAAGGGAGA";
    
    # R matches A or G, so RRR matches any combo of 3 purines
    # Sliding window finds: AAA, AAG, AGG, GGG, GGA, GAG, AGA = 7 matches
    my $hits = $oligo->match($target, max_mismatches => 0);
    is(scalar @$hits, 7, 'R matches all purine combinations');
    is($hits->[0]{matched}, 'AAA', 'first match is AAA');
    is($hits->[3]{matched}, 'GGG', 'fourth match is GGG');
};


subtest 'IUPAC - Y matches pyrimidines' => sub {
    my $oligo = Oligo::Match->new("YY");
    my $target = "CTCT";
    
    my $hits = $oligo->match($target, max_mismatches => 0);
    is(scalar @$hits, 3, 'Y matches C and T');
};

subtest 'IUPAC - W matches weak bases' => sub {
    my $oligo = Oligo::Match->new("WW");
    my $target = "ATAT";
    
    my $hits = $oligo->match($target, max_mismatches => 0);
    is(scalar @$hits, 3, 'W matches A and T');
};

# --- Mismatch tolerance tests ---

subtest 'Allow mismatches' => sub {
    my $oligo = Oligo::Match->new("AAAA");
    my $target = "AATA";  # 1 mismatch
    
    my $hits_0 = $oligo->match($target, max_mismatches => 0);
    is(scalar @$hits_0, 0, 'no match with 0 mismatches allowed');
    
    my $hits_1 = $oligo->match($target, max_mismatches => 1);
    is(scalar @$hits_1, 1, 'match found with 1 mismatch allowed');
    is($hits_1->[0]{mismatches}, 1, 'reports 1 mismatch');
};

subtest 'Multiple mismatches' => sub {
    my $oligo = Oligo::Match->new("AAAA");
    my $target = "TATA";  # 2 mismatches
    
    my $hits = $oligo->match($target, max_mismatches => 2);
    is(scalar @$hits, 1, 'match with 2 mismatches');
    is($hits->[0]{mismatches}, 2, 'reports 2 mismatches');
    is($hits->[0]{identity}, '50.0', '50% identity');
};

# --- Percent identity tests ---

subtest 'Filter by percent identity' => sub {
    my $oligo = Oligo::Match->new("AAAAAAAAAA");  # 10 bp
    my $target = "AAAAAAAATA";  # 1 mismatch = 90% identity
    
    my $hits_95 = $oligo->match($target, percent_identity => 95);
    is(scalar @$hits_95, 0, 'no match at 95% identity threshold');
    
    my $hits_90 = $oligo->match($target, percent_identity => 90);
    is(scalar @$hits_90, 1, 'match at 90% identity threshold');
    
    my $hits_80 = $oligo->match($target, percent_identity => 80);
    is(scalar @$hits_80, 1, 'match at 80% identity threshold');
};

subtest 'Combined mismatch and identity filters' => sub {
    my $oligo = Oligo::Match->new("AAAAA");  # 5 bp
    my $target = "AAATA";  # 1 mismatch = 80% identity
    
    # Both conditions must be met
    my $hits = $oligo->match($target, 
        max_mismatches   => 1,
        percent_identity => 80
    );
    is(scalar @$hits, 1, 'match meets both criteria');
    
    my $hits_strict = $oligo->match($target,
        max_mismatches   => 1,
        percent_identity => 90
    );
    is(scalar @$hits_strict, 0, 'fails identity criterion');
};

# --- Edge cases ---

subtest 'Oligo longer than target' => sub {
    my $oligo = Oligo::Match->new("AAAAAAAAAAAA");
    my $target = "AAAA";
    
    my $hits = $oligo->match($target);
    is(scalar @$hits, 0, 'no match when oligo > target');
};

subtest 'Oligo same length as target' => sub {
    my $oligo = Oligo::Match->new("ATGC");
    my $target = "ATGC";
    
    my $hits = $oligo->match($target, max_mismatches => 0);
    is(scalar @$hits, 1, 'match when oligo == target length');
    is($hits->[0]{pos}, 0, 'position is 0');
};


subtest 'Target with ambiguous bases skipped' => sub {
    my $oligo = Oligo::Match->new("AAA");
    my $target = "AAANAAATTT";
    # Positions: 0=AAA✓, 1=AAN✗, 2=ANA✗, 3=NAA✗, 4=AAA✓, 5=AAT✗, 6=ATT✗, 7=TTT✗
    
    my $hits = $oligo->match($target, max_mismatches => 0);
    is(scalar @$hits, 2, 'finds matches avoiding ambiguous regions');
    is($hits->[0]{pos}, 0, 'first match at position 0');
    is($hits->[1]{pos}, 4, 'second match at position 4');
};
done_testing();
