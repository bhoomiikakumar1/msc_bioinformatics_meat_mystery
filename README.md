# msc_bioinformatics_meat_mystery
## Meat mystery: identifying the bacteria in food-outlet sequences
The data and information within this repository enables an analysis of 100 DNA sequences from 8 different food sources. This analysis determines the number of different sequence clusters, determines which protein is encoded by the DNA (RNA polymerase beta subunit – RpoB) and produces a phylogenetic tree. Associations are also made between the clusters and the food sources.


## 1. Overview of the workflow

| Step | Task | Tool | Script or file |
|---|---|---|---|
| 1 | Prepare the sequences and tag every header with its outlet | bash, sed | `mystery.sh` |
| 2 | Multiple sequence alignment (DNA) | MUSCLE | command in section 4 |
| 3 | Distances, PCoA, k-means, silhouette, representatives | R | `sequence_analysis.Rmd` |
| 4 | Predict ORFs and translate the representatives | Python, Biopython | `find_orf.py` |
| 5 | Identify the protein and choose references and an outgroup | NCBI BLASTp (web) | `table.doc` |
| 6 | Align proteins and trim | phylogeny.fr (web) | `alignment.aln` | `alignment_clean.aln` | `tree_unrooted.nwk` |
| 7 | Phylogeny, rooting, bootstrap, interpretation | R | `phylogenetic_tree.Rmd` |

## 2. Repository contents

```
bioinformatics_meat_mystery/
  README.md
  mystery.sh                  # step 1
  sequence_analysis.Rmd       # step 3
  find_orf.py                 # step 4 
  phylogenetic_tree.Rmd       # step 7
  make_msa_input.py           # optional helper for step 6 (clean headers)
  docs/
    reference_tables.docx     # BLAST hits, chosen references and outgroup
  results/                    # figures, tables, trees  [CHECK: add your outputs]
```

The raw data (`sequences_by_outlet.zip`) and the `muscle` executable are not
stored in the repository. See section 3.

## 3. Software and dependencies

| Software | Version | Used for |
|---|---|---|
| Git Bash (Windows) or any bash shell | [CHECK] | steps 1 and 2 |
| MUSCLE | [CHECK: run `./muscle.exe -version`] | DNA alignment |
| R | 4.6.1 [CHECK] | steps 3 and 7 |
| RStudio | [CHECK] | running the Rmd files |
| Python | 3.15.2 [CHECK] | step 4 |
| Biopython | [CHECK: `pip show biopython`] | reading fasta files and translating |
| NCBI BLAST web service | accessed on [CHECK: date] | step 5 |
| phylogeny.fr "A la carte" | accessed on [CHECK: date] | step 6 |

R packages:

| Package | Used for |
|---|---|
| `ape` | reading alignments, DNA distances, neighbour joining, tree plotting |
| `cluster` | silhouette analysis and PAM |
| `ggplot2` | plots |
| `phangorn` | protein distances, maximum likelihood, bootstrap |
| `phytools` | tree comparison (`cophylo`) |
| `treesurgeon` | rooting (`root_node`) and bootstrap support (`clade_support`) |
| `rmarkdown`, `knitr` | knitting the Rmd files |

Install them in R:

```r
install.packages(c("ape", "cluster", "ggplot2", "phangorn", "phytools",
                   "rmarkdown", "knitr", "remotes"))
remotes::install_github("evo-palaeo/treesurgeon")
```

Install the Python package:

```bash
pip install biopython
```

## 4. How to run the analysis

Run all commands from the project folder. Use quotes around any path that
contains spaces.

### Step 0: get the data

Place `sequences_by_outlet.zip` (the course data) in the project folder.

```bash
unzip sequences_by_outlet.zip
```

### Step 1: tag each sequence with its outlet

```bash
bash mystery.sh
ls working_dir | wc -l   # number of fasta files written
```

`mystery.sh` loops over every `outlet_*` folder and every `.fasta` file, adds
the outlet name to the start of each header with `sed "s/^>/>outlet_XX_/"`, and
writes the new files to `working_dir/`. A header such as `>seq054` becomes
`>outlet_02_seq054`, so the outlet is needed in the further steps.

### Step 2: align the DNA sequences

```bash
cat working_dir/outlet_*.fasta > all_sequences.fasta
grep -c ">" all_sequences.fasta                      # should equal the number of files
./muscle.exe -align all_sequences.fasta -output aligned_sequences.fasta
grep -c ">" aligned_sequences.fasta                  # should be the same number
```

(If your MUSCLE is version 3, use `-in` and `-out` instead of `-align` and
`-output`.)

### Step 3: distances, PCoA, clustering and representatives (R)

Open `sequence_analysis.Rmd` in RStudio, make sure `aligned_sequences.fasta` is
in the working directory, and knit it or run the chunks in order. It:

1. reads the alignment and calculates JC69 distances;
2. runs PCoA and plots it coloured by outlet;
3. runs k-means for k = 2 to 10 and chooses k with the highest mean silhouette
   width (k = [CHECK: your value]);
4. plots the groups and compares them with the outlets;
5. selects one representative per group and saves them:

```r
write.dna(align[rep_names, ], file = "representative_sequences.fasta", format = "fasta")
```

### Step 4: predict ORFs and translate (Python)

```bash
python find_orf.py
```

The script reads `representative_sequences.fasta`, removes alignment gaps,
finds the longest stop-free stretch in each reading frame, translates it, and
writes the proteins to `[CHECK: output file name, for example translated.fas]`.
Run it from the folder that holds `representative_sequences.fasta`.

### Step 5 and 6: BLAST, references, outgroup and protein alignment (manual)

These steps use web tools and cannot be scripted. They are documented in
section 6.

### Step 7: phylogeny (R)

Open `phylogenetic_tree.Rmd`. It needs `alignment_clean.aln` (the trimmed
alignment from phylogeny.fr) in the working directory. It then:

1. builds a neighbour-joining tree and roots it with the outgroup;
2. fits maximum-likelihood trees and compares models with AIC;
3. runs bootstrap replicates and adds support values;
4. plots the rooted tree with labelled tips;
5. gives the nearest reference and bootstrap support for each representative;
6. compares the neighbour-joining and maximum-likelihood trees.

The bootstrap is slow (15 minutes or more for 100 replicates).

## 5. Parameters

| Step | Setting | Value |
|---|---|---|
| Alignment (DNA) | MUSCLE | default parameters |
| DNA distance | `ape::dist.dna` | model `JC69` [CHECK: and whether `pairwise.deletion` was used] |
| PCoA | `cmdscale` | `k = 10`, `eig = TRUE` |
| Clustering | `kmeans` | `nstart = 25`, `set.seed(123)`, on the 10 PCoA axes |
| Number of groups | silhouette analysis | k = 2 to 10, highest mean width chosen |
| Representatives | medoid | smallest mean JC69 distance to the other members of the group |
| ORF search | Python | longest stop-free stretch; genetic code table [CHECK: 11]; frames [CHECK: forward only, or both strands] |
| BLAST | `blastp` | databases UniProtKB/Swiss-Prot and nr (ClusteredNR); max target sequences 5000; other settings default |
| Protein alignment | phylogeny.fr | MUSCLE, default |
| Alignment trimming | phylogeny.fr | Gblocks, default |
| Protein distance | `phangorn::dist.ml` | model `WAG` |
| Neighbour joining | `ape::nj` | negative branch lengths replaced by `1e-6` |
| Maximum likelihood | `phangorn::pml`, `optim.pml` | model `WAG`, also `WAG + Gamma` (`k = 4`), `rearrangement = "NNI"` |
| Model choice | AIC | lowest AIC kept |
| Bootstrap | `bootstrap.pml` | `bs = 100`, `optNni = TRUE`, `multicore = FALSE` |
| Rooting | `treesurgeon::root_node` | outgroup = *Escherichia coli* RpoB ([CHECK: accession, e.g. B7MRB3.1]) |
| Support values | `treesurgeon::clade_support` | `digits = 2` (proportions, 1 = 100%) |

## 6. Manual steps

These cannot be reproduced by running a script, so each is recorded here.

**6.1 Identify the protein (NCBI BLASTp)**

1. Go to https://blast.ncbi.nlm.nih.gov/Blast.cgi and open Protein BLAST.
2. Paste one representative protein (without the stop symbol).
3. Run it against UniProtKB/Swiss-Prot and against nr (ClusteredNR). Set
   Max target sequences to the highest value.
4. For each representative, record the number of hits, E-value range, query
   cover, % identity range, annotation and the taxonomy of the closest hits.

**6.2 Choose four references per representative**

For each representative, four references were chosen from the results using:

- Good similarity score (E-value 0) with at least 90% query coverage.
- Good description (DNA directed RNA polymerase beta subunit). Exclude
hypothetical, incomplete and uncultured sequences. Avoid MULTISPECIES.
- Preferably RefSeq `WP_` or reviewed Swiss-Prot sequences.
- Diversity of species: best match; another species within the same genus; then
other genera, families and/or orders.
- No highly similar sequences from the same species.

The selected references and the reason for each are in
`docs/reference_tables.docx`. 

**6.3 Choose the outgroup**

A further Protein BLAST analysis was performed using Proteobacteria
(Swiss-Prot) as the ‘Organism’ restriction. *Escherichia coli* RpoB was selected
as it is a well-annotated, complete gene encoding RpoB and belongs to a
phylum which does not include those that house the representative species.
The search term used was:

**6.4 Build the input for the protein alignment**

1. Download the reference and outgroup sequences as fasta from the BLAST results
   (Download, FASTA complete sequence) or by accession from NCBI or UniProt.
2. Combine them with the representative proteins (at most 48 sequences, the
   limit of the phylogeny.fr practical).
3. Give each sequence a short header without spaces or special characters, in
   the form `REP_Outlet06_Bifidobacterium`, `REF_Q8G514.1_Bifidobacterium_longum`
   or `OUT_B7MRB3.1_Escherichia_coli`. `make_msa_input.py` can do this from a
   list of names.
4. Save the result as `msa_input.fasta`.

**6.5 Align and trim (phylogeny.fr)**

1. Open phylogeny.fr, choose A la carte, and select MUSCLE for the alignment,
   Gblocks for trimming and BioNJ for the tree (all default settings).
2. Upload `msa_input.fasta` and run it.
3. Download `alignment.aln` and `alignment_clean.aln`. Alignment length before
   trimming and after trimming must be checked

**6.6 Further direction**

Identifying which taxon each group represents, relating the groups to the
outlets, and judging the strength of evidence were done by hand from the BLAST
tables, the tree and the outlet-by-taxon table. Information about the ecology
of each taxon in food was taken from the literature.

## 7. Why these tools and approaches were used

- Command line tools such as bash and sed. Including the name of the outlet at
the beginning of each sequence ensures that they will not be lost or incorrectly
attributed at a later stage. Reproducibility is therefore assured.
MUSCLE. As mentioned earlier, distances are only useful if equivalent sites in
sequences are being analysed. MUSCLE is a widely-used and reliable multi-aligner
which can also be accessed via the command line, and so is easily reproduced.
JC69. This is the most basic substitution model. It accounts for multiple
substitutions occurring at one site. The worksheet for this course uses this
model, meaning that results can be analysed in relation to it.
- PCoA. Although a distance matrix cannot be graphically represented, PCoA
converts it to a coordinate system so that distances are retained as much as
possible. Patterns can then be identified on a graph.
- K-means clustering and silhouette analysis. Unlike some clustering methods, K-
means needs a pre-determined number of groups. Silhouette width provides an
objective measure to assess different k values and so avoids subjective choice
of the number of groups.
- Medoids. As a genuine sequence, medoids can be both translated and analysed
using BLAST (in contrast to a cluster mean). They are selected from the
distance matrix in a non-random manner so that outcomes are reproducible. The
selection was verified using both the closest to centre and PAM methods.
Longest open reading frame. Since the representative gene sections lack an
initiation codon, a requirement for an ATG would cause the protein initiation
site to be lost. Very rarely does a long section of DNA occur by chance that
lacks a stop codon; therefore this is a good indicator of the coding strand.
As the proteins are bacterial in origin, genetic code 11 was employed. The
vertebrate mitochondrial genetic code interprets different codons as stop
codes and caused one sequence to be divided.
- BLASTp. Protein sequences remain identifiable for longer in evolutionary terms
than DNA. Consequently, BLASTp identifies more distantly related proteins
more effectively. In addition to this, whilst Swiss-Prot provides manually
analysed information, ClusteredNR analyses data for a vastly greater range of
organisms.
- Protein alignment with Gblocks. As with BLASTp, protein sequences are analysed
for phylogeny as proteins can be more effectively recognised across greater
evolutionary spans. Gblocks is used to excise areas of the alignment that have
not been well aligned – these would otherwise introduce unwanted artefacts.
Neighbour joining and maximum likelihood. Neighbour joining is quick and
produces an initial tree. Maximum likelihood takes into account the complete
alignment together with a protein evolution model. Different models can then be
assessed using AIC. Analysis of these two approaches reveals whether outcomes
are robust.
- WAG model (with and without gamma). WAG is a common protein substitution
matrix. Gamma enables allowance to be made for differential rates of
evolution at different sites – as is the case for actual proteins. AIC is used
to establish whether the inclusion of this further variable is beneficial.
- Bootstrapping. This highlights the degree to which data back up each branch.
Outgroup rooting. Prior to rooting, trees are not directional. The root is
situated on an external homologous sequence to the group under investigation.

## 8. Outputs

| File | Contents |
|---|---|
| `aligned_sequences.fasta` | DNA alignment of all sequences |
| `representative_sequences.fasta` | one representative DNA sequence per group |
| `[CHECK: protein file]` | translated representative proteins |
| `msa_input.fasta` | proteins for the phylogeny: representatives, references, outgroup |
| `alignment_clean.aln` | trimmed protein alignment |
| `rpob_ML_rooted.nwk` | rooted maximum-likelihood tree with bootstrap values |
| `rpob_ML_tree.pdf` | tree figure |

## 9. Reproducibility notes and limitations

- Random steps use `set.seed(123)`. Bootstrap results can change slightly
  between runs unless a seed is set before `bootstrap.pml`.
- BLAST databases are updated continuously, so rerunning the searches later can
  give different hits. The accessions and the date of the search are recorded
  in `docs/reference_tables.docx`.
- The BLAST and phylogeny.fr steps depend on web services whose versions are not
  controlled.
- Limitations of the analysis: one gene, 100 bootstrap replicates, a distant
  outgroup (about 47% identity), one representative per group, references
  taken from the top BLAST hits, and approximations in the protein model and in
  alignment trimming.

## 10. Declaration

[CHECK: add any declaration of tools or assistance used, as your assignment
requires.]

