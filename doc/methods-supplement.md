## Mitochondrial genome

Five tRNA calls were removed as artefacts: a Pro inside COX2 on the opposite
strand and an Ala/Cys pair in the control region, none of which tRNAscan-SE
called at all (the control-region pair falls in a 23 bp satellite tandem repeat),
plus two 3'-truncated tRNA-Glu copies scoring 39.3 and 35.7 against 95.0 for the
intact copy. Two further calls were retained: the tRNA-Met...ND2 spacer holds a
perfect 111 bp tandem array of three tRNA-Met copies, all scoring 92.1–93.0, over
which HiFi read depth is flat (714× against a 759× mitogenome-wide mean). The same
duplication is present in NC_013871.1, where tRNAscan-SE calls two copies and the
published annotation records the second as an unnamed spacer. Six tRNAs that
MitoFinder had tagged with copy-number suffixes were renamed to the bare NCBI
product names.

Twelve of the 13 protein-coding genes matched their congeneric ortholog to within
8 bp; CYTB was called at 714 bp against 1141 bp. Aligning the congener's CYTB to
our sequence with `blastn` placed the full-length gene at 16,630–17,770 (99.3%
identity over all 1141 bp), an ORF of 380 aa beginning at `ATG` with no internal
stops, so the call was corrected to those coordinates. Its 5' end lies inside a
252 bp tandem duplication that also carries the two degenerate tRNA-Glu copies,
which is where the original call had started.

Five calls turned out to be artefacts and were removed: a tRNA-Pro inside COX2,
a tRNA-Ala/tRNA-Cys pair sitting in a satellite repeat in the control region, and
two stunted tRNA-Glu copies missing their acceptor stem.
The other two are real. The mitogenome carries a tandem array of three near-identical
tRNA-Met copies, all of which fold as intact tRNAs and over which read depth is
flat, so they are not an assembly artefact. The congener has the same duplication --
its published annotation simply files the second copy as an unnamed "spacer".
All three are kept.

The curated release annotation therefore holds 39 genes: 13 protein-coding,
2 rRNA and 24 tRNA. Coordinates and reasons for every removal, rename and
correction are recorded in `config/mito-drop.txt`, `config/mito-rename.txt` and
`config/mito-recoord.txt`.
