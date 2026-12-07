## palm_annot
Scripts, HMMs and search databases for identifying and classifying viral RdRp sequences

### Installation

This version **requires Ubuntu** (or compatible) due to use of precompiled binaries.

1. Clone the repo, e.g. to `~/palm_annot`.

2. Add `~/palm_annot/bin` and `~/palm_annot/py` to your `$PATH`.

3. Make sure execute permission is set on `~/palm_annot/bin/*` and `~/palm_annot/py/*`.

### palm_annot.py

Find RdRp and trim non-RdRp flanking sequence using '150pp150' trimming, i.e.
allow no more than 150aa before the palmprint start and no more than 150aa after palmprint end, partial
palmprints are allowed. This is also called 'palmcore' trimming.

<pre>
usage: palm_annot.py [-h] --input INPUT --seqtype {nt,aa} [--fev FEV] [--rdrp RDRP] [--fullnt FULLNT]
                     [--minscore MINSCORE] [--threads THREADS] [--tmpdir TMPDIR] [--keeptmp {no,yes}]
                     [--white {truncate,replace}] [--whitestr WHITESTR] [--dupes {delete,relabel}]
                     [--pattern PATTERN] [--framestr FRAMESTR] [--minpssmscore MINPSSMSCORE]
                     [--catalytic {report,require}] [--maxmotifspan MAXMOTIFSPAN]

optional arguments:
  -h, --help            show this help message and exit
  --input INPUT         Input FASTA
  --seqtype {nt,aa}     Sequence type (nt or aa)
  --fev FEV             Annotation output file (tab-separated text in field=value format)
  --rdrp RDRP           Trimmed RdRp aa sequences (FASTA)
  --fullnt FULLNT       Full-length nt input sequences where RdRp found (FASTA)
  --minscore MINSCORE   Minimum score for RdRp (0 to 100, default 75)
  --threads THREADS     Number of threads (default don't set thread options)
  --tmpdir TMPDIR       Directory for temporary files (default /tmp)
  --keeptmp {no,yes}    Keep tmp files for trouble-shooting (default no)
  --white {truncate,replace}
                        Remove label white space by truncating or replacing (default truncate)
  --whitestr WHITESTR   Replacement string for --white replace (default '_')
  --dupes {delete,relabel}
                        Eliminate duplicate labels by deleting sequence or relabeling (default delete)
  --pattern PATTERN     Pattern to append to duplicate label, must contain @ which is replaced by 1,2...
                        (default '/dupe@')
  --framestr FRAMESTR   Append this string to translated sequence labels followed by frame -3 .. +3 (default
                        _frame=)
  --minpssmscore MINPSSMSCORE
                        Minimum PSSM score to report hit, 20 is high confidence (default 10.0)
  --catalytic {require,report}
                        Validate conserved catalytic residues (motif A Asp at offset 4, motif B Gly at
                        offset 2, motif C Asp at offset 4) and motif order and spacing.
                        require=reduce the RdRp score for each defect found, so that --minscore
                        discards unreliable calls, report=annotate only, never change the score or
                        discard a hit (default require)
  --maxmotifspan MAXMOTIFSPAN
                        Maximum residues from first to last motif start for --catalytic require,
                        typical value is ~140 (default 400)
</pre>

#### Catalytic residue validation

The palmprint motifs have perfectly conserved catalytic residues: Asp in motif
A (offset 4 of the reported 12-residue motif), Gly in motif B (offset 2 of 14)
and the first Asp of the GDD in motif C (offset 4 of 8). These can be verified
in the consensus annotations of `motif_stos/*.sto`. A missing residue means the
sequence is not a functional RdRp. Hits are also checked for plausible motif
order (ABC, or CAB for permuted palmprints) and spacing, which catches
chimeric annotations where motifs found by different searches are merged from
unrelated regions of the same sequence.

The reported motif window is sometimes off-register by one or two positions, in
which case the residue is present in the motif but not at the expected offset.
That is a weaker defect than a residue which is absent altogether, and a motif
which was not reported at all is weaker still, so defects reduce the RdRp score
by differing amounts rather than rejecting the hit outright:

| defect | penalty |
| --- | --- |
| catalytic residue absent from the motif | &minus;20 |
| present, but 1&ndash;2 positions from the expected offset | &minus;10 |
| motif not reported | &minus;10 |
| motif order or spacing implausible | score set to 0 |

`--minscore` (default 75) then decides what is reported. A single defect leaves
the score above the default threshold, so the hit is still reported but is no
longer a high-confidence call: a sequence which has lost one catalytic residue
scores 80, an off-register window or a missing motif scores 90. Two or more
defects fall below the threshold and are discarded, as are motifs merged from
unrelated regions of the same sequence.

A shift is only recognised within two positions, because motif A has a second
conserved Asp, the gating residue, five positions after the catalytic Asp:
without that limit a sequence which has lost the catalytic Asp is rescued by
its gating Asp and scored as merely off-register.

Results are reported in the fev output as `cat_triad` (the three observed
residues, `?` if the motif was not reported), `cat_ok`, `cat_fail` (the defects
found, e.g. `A:absent`, `B:shift+2`, `C:missing`), `motif_order`, `motif_span`
and, when the score was adjusted, `rdrp_pamerge` (the unadjusted score). A
motif C whose GDD is shifted by one position is re-registered rather than
penalized, reported as `cat_fixC`.

### fev2tsv.py

Convert tab-separated text name=value (fev) format to tab-separated text with
values only and optional header with field names.

<pre>
  --input INPUT         Input file in fev format (required)
  --output OUTPUT       Output file in tsv format (default stdout)
  --fields FIELDS       Comma-separated list of field names
                          (default: all fields found in fev file)
  --nullvalue NULLVALUE
                        String to use if value not specified (default empty string)
  --header {no,yes}     Include tsv header with field names as first line, yes
                        or no (default yes)
</pre>
