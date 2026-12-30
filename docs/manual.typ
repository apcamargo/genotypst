#import "../src/lib.typ": *
#import "template.typ": (
  aa-palettes, aa-residues, nt-palettes, nt-residues, project,
  render-residue-palettes,
)

#show: project.with(
  title: "genotypst: A bioinformatics Typst package for sequence analysis and visualization",
  author: "Antonio Camargo",
)

`genotypst` is a bioinformatics package for Typst that enables analysis and visualization of biological data. It provides functionality for parsing FASTA and Newick files and generating publication-ready visualizations, including multiple sequence alignments, sequence logos, RNA secondary structures, genome maps, and phylogenetic trees.

#outline()

#pagebreak()

= Working with sequence data

`genotypst` provides functions to parse sequence data and produce different visualizations.

== Loading data

The `parse-fasta` function reads FASTA data and returns a dictionary mapping sequence identifiers to their corresponding sequences.

```typ
#let sequences = parse-fasta(read("/docs/data/dna.fna"))
```

#let sequences = parse-fasta(read("/docs/data/dna.fna"))

#raw(repr(sequences), block: true)

== FASTA rendering

Use `render-fasta` to display sequences in the standard FASTA format.

```typ
#context {
  set text(size: 0.8em)
  render-fasta(sequences, max-line-length: 50)
}
```

#align(
  box(context {
    set text(size: 0.8em)
    render-fasta(sequences, max-line-length: 50)
  }),
  center,
)

In this example, `max-line-length` controls how many residues are shown per line (default is 60).

== Pairwise sequence alignment

Pairwise alignment is a method for comparing biological sequences, allowing quantification of sequence similarity and identification of evolutionary relationships between the residues of two sequences. `genotypst` supports both global alignment (end-to-end) @needleman_general_1970 and local alignment (best-matching subsequences) @smith_identification_1981, using dynamic programming with a user-defined scoring scheme (match/mismatch or a substitution matrix) and gap penalties.

The `align-seq-pair` function performs pairwise alignment using either match/mismatch scores or a substitution matrix (see #link(<scoring-matrices>)[Scoring matrices]).

```typ
#let dna_pair_alignment = align-seq-pair(
  "ACT",
  "ACGT",
  match-score: 3,
  mismatch-score: -1,
  gap-penalty: -2,
  mode: "global",
)

#let protein_pair_alignment = align-seq-pair(
  "MAVHLTPEEKS",
  "HLTPEE",
  scoring-matrix-name: "BLOSUM62",
  gap-penalty: -4,
  mode: "local",
)
```

#let dna_pair_alignment = align-seq-pair(
  "ACT",
  "ACGT",
  match-score: 3,
  mismatch-score: -1,
  gap-penalty: -2,
  mode: "global",
)

#let protein_pair_alignment = align-seq-pair(
  "MGRHMTYPEEKS",
  "HLTPEE",
  scoring-matrix-name: "BLOSUM62",
  gap-penalty: -4,
  mode: "local",
)

The DNA example uses a custom match/mismatch model for a global alignment, while the protein example uses BLOSUM62 for a local alignment. The alignment scores are #dna_pair_alignment.score and #protein_pair_alignment.score.

== Rendering pairwise alignments

Pairwise alignments can be rendered using the `render-pair-alignment` function. The example below uses the local protein alignment from the previous section, showing the unaligned regions using a light gray color.

```typ
// Because there may be multiple optimal alignments, `traceback-paths`
// is an array. We use `.at(0)` to visualize the path of the first alignment.
#render-pair-alignment(
  protein_pair_alignment.seq-1,
  protein_pair_alignment.seq-2,
  protein_pair_alignment.traceback-paths.at(0),
  unaligned-color: luma(75%),
)
```

#figure(
  render-pair-alignment(
    protein_pair_alignment.seq-1,
    protein_pair_alignment.seq-2,
    protein_pair_alignment.traceback-paths.at(0),
    unaligned-color: luma(75%),
  ),
  caption: [Local protein alignment with unaligned regions shown in light gray.],
  supplement: none,
  kind: image,
)

== Dynamic programming matrix visualization

Dynamic programming is the core procedure used by the pairwise alignment algorithm: it fills a matrix of optimal scores for all prefix pairs of the two sequences, where each cell stores the best score achievable at that position and arrows indicate the traceback directions that can lead to an optimal alignment. The `render-dp-matrix` function renders the DP matrix of a given alignment, overlaying the traceback path used to produce the final alignment.

```typ
// Pass traceback path directly from align-seq-pair output (end-to-start).
#render-dp-matrix(
  dna_pair_alignment.seq-1,
  dna_pair_alignment.seq-2,
  cell-values: dna_pair_alignment.dp-matrix.scores,
  path: dna_pair_alignment.traceback-paths.at(0),
  arrows: dna_pair_alignment.dp-matrix.arrows,
)
```

#figure(
  render-dp-matrix(
    dna_pair_alignment.seq-1,
    dna_pair_alignment.seq-2,
    cell-values: dna_pair_alignment.dp-matrix.scores,
    path: dna_pair_alignment.traceback-paths.at(0),
    arrows: dna_pair_alignment.dp-matrix.arrows,
  ),
  caption: [Dynamic programming matrix for the DNA alignment, with the optimal path highlighted.],
  supplement: none,
  kind: image,
)

== Scoring matrices <scoring-matrices>

Substitution matrices assign scores for aligning residues in pairwise and multiple sequence alignments, rewarding likely substitutions and penalizing unlikely ones. They represent substitution preferences as log-odds scores derived from observed evolutionary changes. In this way, they guide alignment algorithms by quantifying how plausible it is for one residue to replace another over time, helping produce biologically meaningful alignments. `genotypst` provides scoring matrices from the BLOSUM @henikoff_amino_1992 and PAM @dayhoff_model_1979 families, the MIQS matrix @yamada_revisiting_2014 designed for identifying distantly related proteins, as well as the EDNAFULL matrix for DNA and RNA sequences.

Use `get-scoring-matrix` to retrieve a matrix data and `get-score-from-matrix` to query scores for specific residue pairs.

```typ
#let blosum62 = get-scoring-matrix("BLOSUM62")
#let ar_score = get-score-from-matrix(blosum62, "L", "D")
#text[The substitution score for L vs D in BLOSUM62 is: #ar_score.]
```

#let blosum62 = get-scoring-matrix("BLOSUM62")
#let ar_score = get-score-from-matrix(blosum62, "L", "D")
#raw(
  "The substitution score for L vs D in BLOSUM62 is: " + str(ar_score),
  block: true,
)

You can render the entire scoring matrix using `render-scoring-matrix` function. In the example below `scale-limit: 7` set the color scale limits to -7 to 7.

```typ
#context {
  set text(size: 0.9em)
  render-scoring-matrix(
    blosum62,
    scale-limit: 7,
  )
}
```

#figure(
  context {
    set text(size: 0.9em)
    render-scoring-matrix(
      blosum62,
      scale-limit: 7,
    )
  },
  caption: [BLOSUM62 scoring matrix.],
  supplement: none,
  kind: image,
)

== Multiple sequence alignments

The `render-msa` function displays multiple sequence alignments and can optionally color residues, show the consensus sequence, and display residue conservation.

In the example below:

- `show-colors: true` enables residue coloring based on biochemical properties.
- `show-conservation: true` adds bars above the alignment columns to indicate the residue conservation at each position of the alignment.
- `start: 100` and `end: 145` limit the display to a specific region of interest (residues 100 to 145).

```typ
#let protein_msa = parse-fasta(read("/docs/data/msa.afa"))

#context {
  set text(size: 0.8em)
  render-msa(
    protein_msa,
    start: 100,
    end: 145,
    show-colors: true,
    show-conservation: true,
  )
}
```

#let protein_msa = parse-fasta(read("/docs/data/msa.afa"))

#figure(
  context {
    set text(size: 0.8em)
    render-msa(
      protein_msa,
      start: 100,
      end: 145,
      show-colors: true,
      show-conservation: true,
    )
  },
  caption: [MSA visualization for positions 100--145, with residue coloring, and bars indicating residue conservation.],
  supplement: none,
  kind: image,
)

Residue coloring represents amino acid physicochemical properties. The sequence alphabet (amino acid, DNA, or RNA) is determined automatically and a suitable color palette is applied.

The bars above the alignment indicate the degree of residue conservation at each column.

== Sequence logos

Sequence logos @schneider_sequence_1990 are graphical summaries of residue variation and conservation across positions in a sequence alignment and are commonly used to visualize binding sites, motifs, and functional domains. In a sequence logo, the total height of each stack represents the information content (in bits) at that position, while individual letters are scaled according to their relative frequencies.

In the example below, we visualize the same region as the MSA of the previous section.

```typ
#render-sequence-logo(protein_msa, start: 100, end: 145)
```

#figure(
  render-sequence-logo(protein_msa, start: 100, end: 145),
  caption: [Sequence logo for positions 100--145, showing conservation and residue frequency.],
  supplement: none,
  kind: image,
)

Like `render-msa`, `render-sequence-logo` automatically applies the appropriate color palette based on the sequence alphabet.

== Residue palettes

`genotypst` uses predefined color palettes to assign colors to sequence residues. These palettes can be used to customize residue colors across different visualizations, as described in #link(<specifying-residue-palettes>)[Specifying residue palettes].

=== Amino acid palettes

Amino acids are colored according to their physicochemical properties. Grouping residues by color helps reveal the chemical nature of conserved positions (e.g., whether a position is consistently hydrophobic or charged), which is often important for understanding protein structure, function, and evolution.

#figure(
  render-residue-palettes(aa-residues, aa-palettes),
  caption: [The ten amino acid palettes available in `genotypst`. The labels on the left indicate the palette name, letters within the colored boxes indicate the amino acids, and the colors represent their color in the palette.],
  supplement: none,
  kind: image,
)

=== Nucleic acid palettes

The DNA and RNA palettes assign a distinct color to each nucleotide.

#figure(
  render-residue-palettes(nt-residues, nt-palettes),
  caption: [The four nucleic acid palettes available in `genotypst`. The labels on the left indicate the palette name, letters within the colored boxes indicate the nucleotides, and the colors represent their color in the palette.],
  supplement: none,
  kind: image,
)

= RNA secondary structures

`genotypst` can predict RNA secondary structures from a sequence and render them. The `predict-rna-structure` function takes in a sequence and returns a dictionary containing the predicted structure in dot-bracket notation and scoring metadata.

```typ
#let sequence = "GUACGGCUUCGAUUGAAUCCGUGAUGC"
#let rna-structure-prediction = predict-rna-structure(sequence)
#raw(repr(rna-structure-prediction), block: true)
```

#let sequence = "GUACGGCUUCGAUUGAAUCCGUGAUGC"
#let rna-structure-prediction = predict-rna-structure(sequence)
#raw(repr(rna-structure-prediction), block: true)

To draw the predicted structure, pass the sequence and the returned dot-bracket structure to `render-rna-structure`. In the example below:

- `layout: "rna-puzzler"` selects the RNApuzzler @wiegreffe_rnapuzzler_2019 layout algorithm.
- `show-nucleotide-circles: true` draws a circle around each nucleotide.
- `palette: residue-palette.rna.default` colors the nucleotides with the default RNA palette.
- `position-interval: 10` adds position ticks at intervals of 10 nucleotides.
- `show-terminal-labels: true` adds labels for the 5' and 3' ends.

```typ
#render-rna-structure(
  sequence,
  rna-structure-prediction.structure,
  width: 70mm,
  layout: "rna-puzzler",
  show-nucleotide-circles: true,
  palette: residue-palette.rna.default,
  position-interval: 10,
  show-terminal-labels: true,
)
```

#figure(
  context {
    set text(size: 0.9em)
    render-rna-structure(
      sequence,
      rna-structure-prediction.structure,
      width: 70mm,
      layout: "rna-puzzler",
      show-nucleotide-circles: true,
      palette: residue-palette.rna.default,
      position-interval: 10,
      show-terminal-labels: true,
    )
  },
  caption: [RNA secondary structure with colored nucleotides, position ticks, and terminal labels.],
  supplement: none,
  kind: image,
)

= Rendering genome maps and parsing GFF3 files

Genome maps enable visualization of the genes and other genomic elements within a locus, highlighting their order, orientation, and length. `genotypst` can draw linear maps of a region (`render-linear-genome-map`) and circular maps of a complete molecule (`render-circular-genome-map`).

== Linear genome maps

The `render-linear-genome-map` function produces a genome map from an array of dictionaries, each representing a genomic feature that will be plotted:

- `start` (required): Start coordinate (1-indexed integer).
- `end` (required): End coordinate (1-indexed integer).
- `strand`: Feature orientation (`1` or `"+"` for the positive strand, `-1` or `"-"` for the negative strand). `none` draws an undirected block.
- `label`: Feature label
- `color`: Fill color.

```typ
#let f_plasmid_locus = (
  (start: 65556, end: 66065, strand: -1, label: [_ygfA_]),
  (start: 66118, end: 66407, label: [_oriT_], color: rgb("#696975")),
  (start: 66479, end: 66862, strand: 1, label: [_traM_], color: rgb("#62B9F2")),
  (start: 66977, end: 67055, strand: -1, label: [_finP_]),
  (start: 67049, end: 67738, strand: 1, label: [_traJ_], color: rgb("#F7ED6C")),
  (start: 67837, end: 68232, strand: 1, label: [_traY_]),
  (start: 68265, end: 68630, strand: 1, label: [_traA_]),
  (start: 68645, end: 68956, strand: 1, label: [ _traL_]),
  (start: 68978, end: 69544, strand: 1, label: [_traE_]),
)

#render-linear-genome-map(
  f_plasmid_locus,
  show-coordinate-axis: true,
  unit: "bp",
)
```

#let f_plasmid_locus = (
  (start: 65556, end: 66065, strand: -1, label: [_ygfA_]),
  (start: 66118, end: 66407, label: [_oriT_], color: rgb("#696975")),
  (start: 66479, end: 66862, strand: 1, label: [_traM_], color: rgb("#62B9F2")),
  (start: 66977, end: 67055, strand: -1, label: [_finP_]),
  (start: 67049, end: 67738, strand: 1, label: [_traJ_], color: rgb("#F7ED6C")),
  (start: 67837, end: 68232, strand: 1, label: [_traY_]),
  (start: 68265, end: 68630, strand: 1, label: [_traA_]),
  (start: 68645, end: 68956, strand: 1, label: [ _traL_]),
  (start: 68978, end: 69544, strand: 1, label: [_traE_]),
)

#figure(
  render-linear-genome-map(
    f_plasmid_locus,
    show-coordinate-axis: true,
    unit: "bp",
  ),
  caption: [Genome map showing the genes within the 65,556--69,544 bp region of the F plasmid of _Escherichia coli_ K-12 (GenBank: AP001918.1).],
  supplement: none,
  kind: image,
)

Labels are placed above the genes by default. In the example below:

- `inline-labels: true` draws a label inside its gene when it fits with some padding. Labels are centered on the gene without the outer half of its arrowhead. Labels that do not fit, or that another gene would touch, are drawn off the tracks. So are the labels of genes with a semi-transparent fill.
- `label-color: auto` switches an internal label to black or white when the document text color has too little contrast with the gene. With the default value, `none`, labels always use the document text color.

```typ
#render-linear-genome-map(
  f_plasmid_locus,
  inline-labels: true,
  label-color: auto,
  show-coordinate-axis: true,
  unit: "bp",
)
```

#figure(
  render-linear-genome-map(
    f_plasmid_locus,
    inline-labels: true,
    label-color: auto,
    show-coordinate-axis: true,
    unit: "bp",
  ),
  caption: [Genome map of the same F plasmid region, with labels drawn inside the genes that can hold them.],
  supplement: none,
  kind: image,
)

By default, all features share one track. If two of them overlap by more than 12.5% of the shorter one, the shorter one moves to another track, up if it is on the forward strand and down if it is on the reverse strand. Features without a strand are placed last. Four parameters control the tracks:

- `max-overlap` changes the 12.5% limit. With `0%`, features on the same track never overlap.
- `resolve-overlaps: false` keeps overlapping features on the same track and draws them over each other.
- `strand-layout: "separate-strands"` draws forward features above the backbone and reverse features below it. Overlaps add tracks on each side.
- `track-gap` sets the gap between tracks.

In the F plasmid region, _finP_ and _traJ_ overlap by 9% of _finP_, so they share a track by default. The first map below separates them with `max-overlap: 0%`. The second one has a track for each strand. Features that sit below others have their labels below the tracks.

```typ
#render-linear-genome-map(
  f_plasmid_locus,
  max-overlap: 0%,
  show-coordinate-axis: true,
  unit: "bp",
)

#render-linear-genome-map(
  f_plasmid_locus,
  strand-layout: "separate-strands",
  show-coordinate-axis: true,
  unit: "bp",
)
```

#figure(
  {
    render-linear-genome-map(
      f_plasmid_locus,
      max-overlap: 0%,
      show-coordinate-axis: true,
      unit: "bp",
    )
    v(1em)
    render-linear-genome-map(
      f_plasmid_locus,
      strand-layout: "separate-strands",
      show-coordinate-axis: true,
      unit: "bp",
    )
  },
  caption: [The same F plasmid region without overlaps (top) and with one track per strand (bottom).],
  supplement: none,
  kind: image,
)

== Parsing GFF3 files

If your genomic features are stored in a GFF3 file, you can use the `parse-gff` function to parse the file and return an array of dictionaries suitable as input to `render-linear-genome-map` and `render-circular-genome-map`.

In the example below:

- `feature-types`: Return only features of the specified types.
- `range`: Return only features within the specified genomic range, defined as `(accession, start, end)`.
- `exclude-partial`: Exclude genes that are not fully contained within the specified range.
- `label-attribute`: Use this feature attribute as the label in the genome map.

```typst
#let parsed_gff3_data = parse-gff(
  read("data/NC_002483.gff3"),
  feature-types: ("CDS", "pseudogene"),
  range: ("NC_002483.1", 68960, 82550),
  exclude-partial: true,
  label-attribute: "product",
)

#render-linear-genome-map(
  parsed_gff3_data,
  show-coordinate-axis: true,
  show-scale-bar: true,
  unit: "bp",
)
```

#let parsed_gff3_data = parse-gff(
  read("data/NC_002483.gff3"),
  feature-types: ("CDS", "pseudogene"),
  range: ("NC_002483.1", 68960, 82550),
  exclude-partial: true,
  label-attribute: "product",
)

#render-linear-genome-map(
  parsed_gff3_data,
  show-coordinate-axis: true,
  show-scale-bar: true,
  unit: "bp",
)

== Circular genome maps

The `render-circular-genome-map` function draws a complete circular molecule, such as a plasmid or an organellar genome. It takes the same feature dictionaries as `render-linear-genome-map`. In the example below:

- `genome-length` sets the length of the molecule. By default, it is the largest feature coordinate, so the map has no gap after the last feature unless you set it.
- `inline-labels: true` draws labels inside the features that can hold them. The text follows the curve of the feature.
- `label-side: "strand"` draws the other labels inside the map for features on the reverse strand and outside it for the rest. Use `"outside"` (the default) or `"inside"` to keep them on one side. Labels that do not fit inside the map are drawn outside.
- `center-label` adds content to the center of the map.

```typ
#let mitochondrion_colors = (
  "CDS": rgb("#F2D3DE"),
  "rRNA": rgb("#C9DFA9"),
  "tRNA": rgb("#A8CFF7"),
)

#let mitochondrion = parse-gff(
  read("data/NC_012920.gff3"),
  feature-types: ("CDS", "rRNA", "tRNA"),
  label-attribute: "gene",
).map(feature => (
  ..feature,
  color: mitochondrion_colors.at(feature.feature-type),
))

#render-circular-genome-map(
  mitochondrion,
  genome-length: 16569,
  width: 75%,
  inline-labels: true,
  label-side: "strand",
  show-coordinate-axis: true,
  center-label: [*Human mitochondrion* \ 16,569 bp],
)
```

#let mitochondrion_colors = (
  "CDS": rgb("#F2D3DE"),
  "rRNA": rgb("#C9DFA9"),
  "tRNA": rgb("#A8CFF7"),
)

#let mitochondrion = parse-gff(
  read("data/NC_012920.gff3"),
  feature-types: ("CDS", "rRNA", "tRNA"),
  label-attribute: "gene",
).map(feature => (
  ..feature,
  color: mitochondrion_colors.at(feature.feature-type),
))

#figure(
  render-circular-genome-map(
    mitochondrion,
    genome-length: 16569,
    width: 75%,
    inline-labels: true,
    label-side: "strand",
    show-coordinate-axis: true,
    center-label: [*Human mitochondrion* \ 16,569 bp],
  ),
  caption: [Circular map of the human mitochondrial genome (RefSeq: NC_012920.1).],
  supplement: none,
  kind: image,
)

Overlaps are resolved as in linear maps, with rings instead of tracks. Features on the forward strand move outward and features on the reverse strand move inward. That is why _ATP8_ sits outside _ATP6_ in the map above. The `strand-layout`, `resolve-overlaps`, `max-overlap`, and `track-gap` parameters work the same way. In the example below:

- `strand-layout: "separate-strands"` draws forward features outside the backbone and reverse features inside it.
- `rotation` turns the map clockwise. Without rotation, the first position is at the top.
- `show-scale-bar: true` draws a scale bar below the map. Its length is measured along the backbone, so the same distance looks longer on outer rings and shorter on inner ones.

```typ
#let f_plasmid = parse-gff(
  read("data/NC_002483.gff3"),
  feature-types: "CDS",
  label-attribute: "gene",
).map(feature => (
  ..feature,
  color: if feature.strand == 1 { rgb("#62B9F2") } else { rgb("#F7ED6C") },
))

#render-circular-genome-map(
  f_plasmid,
  genome-length: 99159,
  width: 80%,
  strand-layout: "separate-strands",
  rotation: 90deg,
  label-size: 0.75em,
  show-coordinate-axis: true,
  show-scale-bar: true,
  unit: "bp",
  center-label: [*F plasmid* \ 99,159 bp],
)
```

#let f_plasmid = parse-gff(
  read("data/NC_002483.gff3"),
  feature-types: "CDS",
  label-attribute: "gene",
).map(feature => (
  ..feature,
  color: if feature.strand == 1 { rgb("#62B9F2") } else { rgb("#F7ED6C") },
))

#figure(
  render-circular-genome-map(
    f_plasmid,
    genome-length: 99159,
    width: 80%,
    strand-layout: "separate-strands",
    rotation: 90deg,
    label-size: 0.75em,
    show-coordinate-axis: true,
    show-scale-bar: true,
    unit: "bp",
    center-label: [*F plasmid* \ 99,159 bp],
  ),
  caption: [Circular map of the F plasmid of _Escherichia coli_ K-12 (RefSeq: NC_002483.1), rotated by 90° and with one ring per strand.],
  supplement: none,
  kind: image,
)

A feature that crosses the origin can be written in two ways. On a 5,000 bp plasmid, `(start: 4800, end: 200)` and `(start: 4800, end: 5200)` draw the same feature. The second form is the one used in GFF3 files, and it requires `genome-length`. The order of the coordinates never sets the direction of a feature. A gene on the reverse strand between positions 200 and 900 must have `start: 200`, `end: 900`, and `strand: -1`. If you swap its coordinates, it covers the rest of the circle.

= Working with phylogenetic trees

`genotypst` includes functions to parse and render phylogenetic trees. Trees can be created by parsing Newick-formatted strings with `parse-newick` or by manually constructing nested dictionary structures.

```typst
#let parsed_newick_tree = parse-newick(
  "(('Leaf A':0.2,'Leaf B':0.1)'Internal node':0.3,'Leaf C':0.6)Root;"
)

#let manual_tree = (
  rooted: true,
  name: text(weight: "bold")[Root],
  length: none,
  children: (
    (
      name: text(fill: orange)[Internal node],
      length: 0.3,
      children: (
        (name: text[_Leaf A_], length: 0.2, children: none),
        (name: "Leaf B", length: 0.1, children: none),
      ),
    ),
    (name: text(fill:blue)[Leaf C], length: 0.6, children: none),
  ),
)
```

== Visualizing trees

`genotypst` can produce visualizations of phylogenetic trees. To illustrate this, we will read and render a Newick file containing a phylogeny of the _Hominoidea_ superfamily, which was extracted from the Ensembl Compara species tree @herrero_ensembl_2016.

```typst
#let hominoidea_tree = parse-newick(read("/docs/data/hominoidea.nwk"))
```

#let hominoidea_tree = parse-newick(read("/docs/data/hominoidea.nwk"))

Two types of trees can be produced: rectangular trees (`render-rectangular-tree`) and unrooted trees (`render-unrooted-tree`). In the examples below:

- `tip-label-italics: true` renders tip labels in italics.
- `orientation: "horizontal"` sets the rectangular tree to be oriented horizontally. It can also be set to `"vertical"` for a vertical layout.
- `align-tip-labels: true` aligns tip labels and connects them to branches with dotted leader lines.
- `show-internal-labels: false` hides internal node labels.
- `layout: "daylight"` applies the daylight layout algorithm to the unrooted tree. The default layout is `"equal-angle"`.

```typst
#context {
  set text(size: 0.9em)
  render-rectangular-tree(
    hominoidea_tree,
    tip-label-italics: true,
    orientation: "horizontal",
    align-tip-labels: true,
  )
  render-unrooted-tree(
    hominoidea_tree,
    tip-label-italics: true,
    show-internal-labels: false,
    layout: "daylight",
  )
}
```

#grid(
  columns: (1fr, 1fr),
  gutter: 0.45cm,
  figure(
    context {
      set text(size: 0.9em)
      render-rectangular-tree(
        hominoidea_tree,
        tip-label-italics: true,
        orientation: "horizontal",
        align-tip-labels: true,
      )
    },
    caption: [Horizontal rectangular tree.],
    supplement: none,
  ),
  figure(
    context {
      set text(size: 0.9em)
      render-unrooted-tree(
        hominoidea_tree,
        tip-label-italics: true,
        show-internal-labels: false,
        layout: "daylight",
      )
    },
    caption: [Unrooted tree using the daylight layout.],
    supplement: none,
  ),

  align: center + bottom,
)

= Customizing visualizations

== Font selection

By default, the visualizations produced by `genotypst` are rendered using the default document font. To control font size or font family for these visualizations, wrap the rendering function in a `context` block and set the desired text properties.

```typ
#let dna_msa = (
  "seq1": "AGTCTCAAGATAACTTTCGAAACAAAC",
  "seq2": "AGTTTCCAAGTGGATTTGGAATTGAAC",
  "seq3": "ACTCT-CGGATGGATTCGGATACAAAC",
  "seq4": "AGTCT---GATTGATGTGGATACAAAC",
  "seq5": "AGTCT--GGGTGGATTTGG-AACAAAT",
  "seq6": "CAGTGCTCCCTGGTGGTGG-ACCATCT",
  "seq7": "AGTCTCAAGACGGATACTG--ATGCCC",
)

#context {
  set text(font: "Maple Mono", size: 0.785em)
  render-msa(dna_msa)
}
```

#let dna_msa = (
  "seq1": "AGTCTCAAGATAACTTTCGAAACAAAC",
  "seq2": "AGTTTCCAAGTGGATTTGGAATTGAAC",
  "seq3": "ACTCT-CGGATGGATTCGGATACAAAC",
  "seq4": "AGTCT---GATTGATGTGGATACAAAC",
  "seq5": "AGTCT--GGGTGGATTTGG-AACAAAT",
  "seq6": "CAGTGCTCCCTGGTGGTGG-ACCATCT",
  "seq7": "AGTCTCAAGACGGATACTG--ATGCCC",
)

#grid(
  columns: (1fr, 1fr),
  align: center + bottom,
  figure(
    context {
      set text(size: 0.83em)
      render-msa(dna_msa, breakable: false)
    },
    caption: [Default document font.],
    supplement: none,
  ),
  figure(
    context {
      set text(font: "Maple Mono", size: 0.78em)
      render-msa(dna_msa, breakable: false)
    },
    caption: [Custom font (Maple Mono).],
    supplement: none,
  ),
)

```typ
#context {
  show text: set text(font: "Libertinus Serif")
  render-pair-alignment(
    protein_pair_alignment.seq-1,
    protein_pair_alignment.seq-2,
    protein_pair_alignment.traceback-paths.at(0),
  )
}
```

#grid(
  columns: (1fr, 1fr),
  align: center + bottom,
  figure(
    render-pair-alignment(
      protein_pair_alignment.seq-1,
      protein_pair_alignment.seq-2,
      protein_pair_alignment.traceback-paths.at(0),
    ),
    caption: [Default document font.],
    supplement: none,
  ),
  figure(
    context {
      show text: set text(font: "Libertinus Serif")
      render-pair-alignment(
        protein_pair_alignment.seq-1,
        protein_pair_alignment.seq-2,
        protein_pair_alignment.traceback-paths.at(0),
      )
    },
    caption: [Custom font (Libertinus Serif).],
    supplement: none,
  ),
)

```typ
#context {
  show text: set text(font: "Libertinus Serif")
  render-sequence-logo(dna_msa)
}
```

#grid(
  rows: (auto, auto),
  align: center + bottom,
  figure(
    render-sequence-logo(dna_msa),
    caption: [Default document font.],
    supplement: none,
  ),
  figure(
    context {
      show text: set text(font: "Libertinus Serif")
      render-sequence-logo(dna_msa)
    },
    caption: [Custom font (Libertinus Serif).],
    supplement: none,
  ),
)

```typ
#context {
  show text: set text(font: "Libertinus Serif")
  render-linear-genome-map(f_plasmid_locus)
}
```

#grid(
  columns: (1fr, 1fr),
  align: center + bottom,
  gutter: 0.8cm,
  figure(
    render-linear-genome-map(f_plasmid_locus),
    caption: [Default document font.],
    supplement: none,
  ),
  figure(
    context {
      show text: set text(font: "Libertinus Serif")
      render-linear-genome-map(f_plasmid_locus)
    },
    caption: [Custom font (Libertinus Serif).],
    supplement: none,
  ),
)

```typ
#let hominoidea_tree = parse-newick(read("/docs/data/hominoidea.nwk"))
#context {
  show text: set text(font: "Libertinus Serif", size: 0.9em)
  #render-rectangular-tree(hominoidea_tree, tip-label-italics: true)
}
```

#grid(
  columns: (1fr, 1fr),
  align: center + bottom,
  gutter: 0.65cm,
  figure(
    context {
      set text(size: 0.9em)
      render-rectangular-tree(
        hominoidea_tree,
        tip-label-italics: true,
        orientation: "horizontal",
      )
    },
    caption: [Default document font.],
    supplement: none,
  ),
  figure(
    context {
      show text: set text(font: "Libertinus Serif", size: 0.9em)
      render-rectangular-tree(
        hominoidea_tree,
        tip-label-italics: true,
        orientation: "horizontal",
      )
    },
    caption: [Custom font (Libertinus Serif).],
    supplement: none,
  ),
)

=== Specifying residue palettes <specifying-residue-palettes>

If you want to use an alternative palette to color residues, you can provide a dictionary to the `palette` parameter of `render-msa` and `render-sequence-logo`. The provided palette can be either custom or one provided by `genotypst` under `residue-palette`.

For example, to color residues in a MSA according to their charge, you can use the `charge` palette:

```typ
#context {
  set text(size: 0.8em)
  render-msa(
    protein_msa,
    start: 100,
    end: 145,
    show-colors: true,
    palette: residue-palette.aa.charge,
  )
}
```

#figure(
  context {
    set text(size: 0.8em)
    render-msa(
      protein_msa,
      start: 100,
      end: 145,
      show-colors: true,
      palette: residue-palette.aa.charge,
    )
  },
  caption: [MSA visualization for positions 100--145 using the `charge` amino acid color palette.],
  supplement: none,
  kind: image,
)

To use the Dayhoff amino acid color palette in a sequence logo:

```typ
#render-sequence-logo(
  protein_msa,
  start: 100,
  end: 145,
  palette: residue-palette.aa.dayhoff,
)
```

#figure(
  render-sequence-logo(
    protein_msa,
    start: 100,
    end: 145,
    palette: residue-palette.aa.dayhoff,
  ),
  caption: [Sequence logo for positions 100--145 using the Dayhoff amino acid color palette.],
  supplement: none,
)

#bibliography("literature.yaml", style: "nature")
