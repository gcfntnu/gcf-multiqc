# Synthetic small-RNA report logs

All counts in this directory are invented. No scientific tool was run to make them. The files are laid out like the
report logs that the gcf-workflows small-RNA `smallrna_mudata.py export` writes from a route's MuData object, one
`<sample>.smallrna.json` per sample (gcfntnu/gcf-multiqc#13).

- **`unitas/` and `biocore/`** hold the class rows of each route, in the route's order:
  - UNITAS: `no annotation|piRNA cluster`, `no annotation|unannotated` and `low_complexity`;
  - biocore 2.0: `hairpin|nuclear` and `no annotation|no feature|unusable|unaligned`.
- **One matched input:** both routes quantify the same synthetic filtered reads, so a sample has the same
  `filtered_reads` in both, while the routes divide them differently.
- **Sample ID `001`** has a leading zero, which must survive as written.
- **Fractional counts** stand for reads shared between classes.
- **Read lengths** have other shapes in `S2` than in `001`, so the samples' lines differ in the length plots.
- **Spike-ins** are counted by the spike-in filter (`spikein_counted_by`).
- **Small rows:** several classes have less than 1 % of the filtered reads in both samples (e.g. hairpin, the
  mitochondrial tRNA, spike-in), so the plots draw them together.
- **Invariants:**
  - the classes add up to `filtered_reads`;
  - the misc ncRNA families add up to the `misc ncRNA` classes;
  - each class's read lengths add up to its reads, and each family's to the family's;
  - at every length, the families add up to the misc ncRNA class (whose lengths are the families' sum);
  - `mirna_top10_reads` ≤ `mirna_table_reads` ≤ the `miRNA` class, and no more miRNAs at 10 reads than at 3.
