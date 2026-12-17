#!/usr/bin/perl
# Notation linter for the pmsimstats-ng compendium.
# Checks the NOTATION.md rules against each manuscript source.
# Prose only: fenced R chunks are skipped entirely.
use strict;
use warnings;
use Cwd qw(abs_path);

my %count;

# Shorthand phrases flagged for review (CLAUDE.md, 2026-12-16).
my @shorthand = (
  ['refined-settings',   qr/\brefined settings\b/i],
  ['earlier-settings',   qr/\bearlier (?:[\w-]+ )?settings\b/i],
  ['builder',            qr/\bthe builder\b/i],
  ['stock-covariance',   qr/\bstock covariance\b/i],
  ['normal-reference',   qr/\bnormal reference\b/i],
  ['reference-dist',     qr/\breference distribution\b/i],
  ['phase-0',            qr/\bPhase 0\b/i],
  ['the-gap',            qr/\b(?:on-minus-off|the) gap\b/i],
  ['the-stop',           qr/\bthe stop\b(?! (?:on|of a))/i],
  ['peak-scale',         qr/\bpeak scale\b/i],
  ['design-part',        qr/\bdesign part\b/i],
  ['pre-exposure-guard', qr/\bpre-exposure guard\b/i],
  ['schedule-term',      qr/\b(?:schedule|component) term\b/i],
  ['one-process',        qr/\bone-process\b/i],
  ['usual-generator',    qr/\busual (?:generator|one)\b/i],
  ['sim-arm',            qr/\b(?:mixed-model arm|that arm is)\b/i],
  ['cross-form',         qr/\bcross form\b/i],
  ['same-vignette',      qr/\bsame vignette\b/i],
  ['exposure-weighted',  qr/\bexposure-weighted drug indicator\b/i],
  ['matrix-block',       qr/\b(?:response|biomarker|positive-variance) block\b/i],
  ['release-tag',        qr/\b\d+\.\d+\.\d+ tag\b/i],
  # 'Gaussian' for the distribution (2026-12-16). Exempt: 'normal
  # approximation' (the sample-size term) and 'joint normality'.
  ['normal',             qr/\bnormal\b(?!\s+approximation)|\bnormally distributed\b/i],
  # Correlation names of story-12 (2026-12-16): serial correlation,
  # same-visit and lagged cross-process correlation, correlation
  # structure, prognostic correlation, repeatable share.
  ['temporal-corr',      qr/\btemporal (?:correlation|kernel|matrix)\b/i],
  ['within-process',     qr/\bwithin-process (?:structure|correlation)\b/i],
  ['corr-between-visits', qr/\bcorrelation between visits\b/i],
  ['prognostic-link',    qr/\bprognostic links?\b/i],
  ['persistence',        qr/\bpersistence\b/i],
);

for my $file (@ARGV) {
  open my $fh, '<', $file or die "$file: $!";
  my ($in_chunk, $ln, $span_depth) = (0, 0, 0);
  my @hits;
  while (my $line = <$fh>) {
    $ln++;
    if ($line =~ /^```\{/)              { $in_chunk = 1; next }
    elsif ($line =~ /^```\s*$/)         { $in_chunk = 0; next }
    elsif ($line =~ /\\begin\{verbatim\}/) { $in_chunk = 1; next }
    elsif ($line =~ /\\end\{verbatim\}/)   { $in_chunk = 0; next }
    next if $in_chunk;

    # Strip protected spans: \texttt{...}, `...`, and \item labels of
    # code listings. What remains is reader-facing prose and math.
    my $p = $line;
    # A code span opened on an earlier line: drop text up to the brace
    # that closes it (depth counted), or the whole line if none does.
    if ($span_depth > 0) {
      my $k = 0;
      while ($k < length $p && $span_depth > 0) {
        my $ch = substr $p, $k, 1;
        $span_depth++ if $ch eq '{';
        $span_depth-- if $ch eq '}';
        $k++;
      }
      $p = substr $p, $k;
    }
    # one level of brace nesting, so \texttt{a \textasciitilde{} b} works
    $p =~ s{\\texttt\{(?:[^{}]|\{[^{}]*\})*\}}{}g;
    # \code{} is the compendium's \texttt wrapper for R identifiers
    $p =~ s{\\code\{(?:[^{}]|\{[^{}]*\})*\}}{}g if $file =~ /\.tex$/;
    # A span still open at end of line continues onto the next line.
    my $open = $file =~ /\.tex$/ ? qr/\\(?:texttt|code)\{/ : qr/\\texttt\{/;
    if ($p =~ /$open/g) {
      my $start = pos($p) - length($&);
      my $rest = substr $p, pos($p);
      my $d = 1;
      $d += () = $rest =~ /\{/g;
      $d -= () = $rest =~ /\}/g;
      if ($d > 0) { $span_depth = $d; $p = substr $p, 0, $start }
    }
    $p =~ s{\\verb\{(?:[^{}]|\{[^{}]*\})*\}}{}g;
    $p =~ s/`[^`]*`//g;
    $p =~ s/\\verb\|[^|]*\|//g;

    # N1: bare Dbc outside code context (should be $D_{bc}$)
    push @hits, "$ln bare-Dbc" if $p =~ /(?<![\w\\{])Dbc(?![\w}])/;
    # N1: Sx used as a symbol outside code context (should be Y)
    push @hits, "$ln bare-Sx"  if $p =~ /(?<![\w\\{])Sx(?![\w}])/;
    # N6: legacy specification labels. The ladder analyses are
    # labeled A0-A6 in papers 02 (2026-11-11) and 15 (2026-11-18),
    # NOTATION.md Part 3, so those sources and NOTATION.md are exempt.
    push @hits, "$ln legacy-spec-label"
      if $p =~ /(?<![\w])A[123](?![\w])/
         && (abs_path($file) // $file) !~ m{/analysis/report/(?:02-carryover-sensitivity|15-prognostic-biomarker)/|/NOTATION\.md$};
    # N3: half-life quoted in days without a units statement is
    # checked separately; here just record day-denominated half-lives
    push @hits, "$ln halflife-days" if $p =~ /t_\{1\/2\}[^.]{0,40}\bdays\b/;
    # N7: N is the total across paths, so a value of N may never be
    # given directly as a per-path count. Naming a per-path number
    # alongside the total ("$N = 140$ (70 per path)") is compliant and
    # must not fire, so only an N whose own value is immediately
    # qualified as per-path counts as a violation.
    push @hits, "$ln N-per-path"
      if $p =~ /\$?N\$?\s*(?:=|\\in)\s*\$?[\d,.{}\\\s]{1,12}\$?\s*
                (?:participants?\s+|subjects?\s+)?
                per\s+(?:randomization\s+)?path\b/x;
    # GP-37: plain $E( for expected value (should be $\mathbb{E}($)
    # Fires on $E( or $E[ but not $\mathbb{E}( or subscripted $E_t(
    # Known false positive: ch11 declares $E(t)$ as a local PK/PD
    # symbol (the turnover target / exposure), explicitly distinct from
    # $\mathbb{E}$. The linter cannot distinguish local-symbol uses.
    push @hits, "$ln bare-E-expect"
      if $p =~ /\$E\s*[\(\[]/;
    # GP-37: plain $N( for the normal law (should be $\mathcal{N}($)
    # Fires on $N( but not $\mathcal{N}( or $N =$ or $N_i$
    push @hits, "$ln bare-N-normal"
      if $p =~ /\$N\s*\(/;
    # S1: shorthand phrases (CLAUDE.md 'No shorthand in report
    # prose'). A hit asks for review, not automatic rewording: a term
    # also fires where it is defined. Phrases split across two source
    # lines are not caught.
    for my $s (@shorthand) {
      push @hits, "$ln shorthand:$s->[0]" if $p =~ $s->[1];
    }
  }
  close $fh;
  # A day-denominated half-life is compliant if the file carries an
  # explicit units paragraph giving the day/week conversion.
  my $has_units = do {
    open my $g, '<', $file or die $!;
    local $/; my $all = <$g>; close $g;
    # Markdown **Units.** or LaTeX \textbf{Units.} paragraph
    $all =~ /\*\*Units\.\*\*|\\textbf\{Units\.\}/ ? 1 : 0;
  };
  @hits = grep { !/halflife-days/ } @hits if $has_units;

  my %by;
  for (@hits) { my ($l, $k) = split ' '; push @{$by{$k}}, $l }
  my @out;
  for my $k (sort keys %by) {
    my @l = @{$by{$k}};
    push @out, sprintf('%s x%d (line%s %s)', $k, scalar @l,
      (@l > 1 ? 's' : ''), join(',', @l[0 .. ($#l > 2 ? 2 : $#l)]) . ($#l > 2 ? ',...' : ''));
    $count{$k} += scalar @l;
  }
  printf "%-54s %s\n", $file, (@out ? join('; ', @out) : 'clean');
}

print "\nTOTALS: ", join(', ', map { "$_=$count{$_}" } sort keys %count), "\n"
  if %count;
