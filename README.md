[![Actions Status](https://github.com/telatin/perl-oligo-match/actions/workflows/test.yml/badge.svg?branch=main)](https://github.com/telatin/perl-oligo-match/actions?workflow=test)
# NAME

Oligo::Match - Match oligonucleotides (with IUPAC degeneracy) against DNA sequences

# SYNOPSIS

    use Oligo::Match;
    
    # Create oligo (supports IUPAC degenerate bases)
    my $oligo = Oligo::Match->new("AGWSNNNAAT");
    
    # Find matches in target sequence
    my $hits = $oligo->match($dna_sequence,
        max_mismatches   => 2,
        percent_identity => 80,
    );
    
    for my $hit (@$hits) {
        say "Position: $hit->{pos}, Mismatches: $hit->{mismatches}";
    }

# AUTHOR

Andrea Telatin
