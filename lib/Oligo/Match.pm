package Oligo::Match;
use 5.016;
use strict;
use warnings;

our $VERSION = "0.01";

# IUPAC degenerate base codes -> matching bases
my %IUPAC = (
    'A' => 'A',
    'T' => 'T',
    'G' => 'G',
    'C' => 'C',
    'R' => 'AG',      # puRine
    'Y' => 'CT',      # pYrimidine
    'S' => 'GC',      # Strong
    'W' => 'AT',      # Weak
    'K' => 'GT',      # Keto
    'M' => 'AC',      # aMino
    'B' => 'CGT',     # not A
    'D' => 'AGT',     # not C
    'H' => 'ACT',     # not G
    'V' => 'ACG',     # not T
    'N' => 'ACGT',    # aNy
);

# Constructor: create oligo object from sequence string
sub new {
    my ($class, $sequence) = @_;
    
    die "No sequence provided" unless defined $sequence;
    
    # Normalize to uppercase
    $sequence = uc($sequence);
    
    # Validate sequence contains only valid IUPAC characters
    if ($sequence =~ /[^ATGCRYSWKMBDHVN]/) {
        die "Invalid character in sequence. Use IUPAC codes only.";
    }
    
    my $self = {
        sequence => $sequence,
        size   => length($sequence),
    };
    
    return bless $self, $class;
}

# Accessors
sub sequence { shift->{sequence} }
sub size   { shift->{size} }

# Check if oligo base matches target base (handles degeneracy)
sub _base_matches {
    my ($oligo_base, $target_base) = @_;
    my $allowed = $IUPAC{$oligo_base} // '';
    return index($allowed, $target_base) >= 0 ? 1 : 0;
}

# Count mismatches between oligo and a substring
sub _count_mismatches {
    my ($self, $target_substr) = @_;
    
    my $mismatches = 0;
    my @oligo_bases  = split //, $self->{sequence};
    my @target_bases = split //, uc($target_substr);
    
    for my $i (0 .. $#oligo_bases) {
        unless (_base_matches($oligo_bases[$i], $target_bases[$i])) {
            $mismatches++;
        }
    }
    return $mismatches;
}

# Main matching method
# Returns arrayref of hashrefs: [{pos => N, mismatches => M, identity => P}, ...]
sub match {
    my ($self, $target, %opts) = @_;
    
    # Default parameters
    my $max_mismatches   = $opts{max_mismatches}   // $self->{size};  # allow all by default
    my $min_identity     = $opts{percent_identity} // 0;                # 0-100 scale
    
    die "No target sequence provided" unless defined $target;
    
    $target = uc($target);
    my $oligo_len  = $self->{size};
    my $target_len = length($target);
    
    return [] if $oligo_len > $target_len;
    
    my @matches;
    
    # Slide oligo across target sequence
    for my $pos (0 .. $target_len - $oligo_len) {
        my $substr = substr($target, $pos, $oligo_len);
        
        # Skip if target contains non-ATGC (ambiguous target not supported)
        next if $substr =~ /[^ATGC]/;
        
        my $mismatches = $self->_count_mismatches($substr);
        my $identity   = 100 * ($oligo_len - $mismatches) / $oligo_len;
        
        # Check if match meets criteria
        if ($mismatches <= $max_mismatches && $identity >= $min_identity) {
            push @matches, {
                pos        => $pos,           # 0-based position
                mismatches => $mismatches,
                identity   => sprintf("%.1f", $identity),
                matched    => $substr,
            };
        }
    }
    
    return \@matches;
}

1;

__END__

=head1 NAME

Oligo::Match - Match oligonucleotides (with IUPAC degeneracy) against DNA sequences

=head1 SYNOPSIS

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

=head1 AUTHOR

Andrea Telatin

=cut
