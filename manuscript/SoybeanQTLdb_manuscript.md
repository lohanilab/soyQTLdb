# SoybeanQTLdb: three decades of soybean QTL on one genome, and what they say about trait architecture

Ankush Sharma^1^, [co-authors]^, Andrew H. Paterson^1^

^1^ Plant Genome Mapping Laboratory, Department of Crop and Soil Sciences, University of Georgia, Athens,
GA 30602, USA

Corresponding author: Ankush Sharma (ankush.sharma@uga.edu)

Running head: Soybean QTL on one genome

Submitted to *The Plant Genome*

---

## CORE IDEAS

- SoybeanQTLdb places 16,661 QTL and GWAS associations from 568 publications on one assembly, Wm82.a4.
- 5,461 loci from 181 papers were recovered from supplementary tables that no current database indexes.
- A genome-wide physical meta-analysis of all sources gives 936 meta-QTL with a median interval of 345 kb.
- Soybean mapped loci concentrate in the gene-poor half of the genome; meta-analysis moves them back toward genes.
- Against a gene-density-matched null, QTL clustering, trait co-location and duplicate-region sharing are not significant.

## ABSTRACT

Three decades of soybean [*Glycine max* (L.) Merr.] quantitative trait locus (QTL) and genome-wide
association study (GWAS) results are spread over several databases that use different assemblies, genetic
maps and trait vocabularies, which makes it laborious to ask what has been mapped to a region. We built
SoybeanQTLdb, in which every record is placed on the Williams 82 a4 assembly and carries the evidence for
its position. It holds 16,661 QTL and GWAS associations from 568 publications dated 1990 to 2026, 457
published meta-QTL, 8,685 marker positions on 26 genetic maps and 269 cloned genes, drawn from SoyBase,
SoyOmics, the SSBP meta-GWAS atlas, published meta-analyses and the primary literature; 5,461 loci from
181 papers were recovered from supplementary tables that no current database indexes, and they contribute
191 studies that no other source supplies. Positions published in centimorgans, on Wm82.a1, Wm82.a2 or
Zhonghuang 13 were converted through whole-genome alignments, marker positions or gene anchors, and the
method is recorded for each record. On this harmonised layer we ran a genome-wide physical meta-analysis
across all sources, which resolved 936 meta-QTL with a median confidence interval of 345 kb, about a third
of the median biparental QTL interval. Half of the soybean genome is gene-poor and
recombination-suppressed, holding 13.8% of genes; QTL and GWAS associations fall there far more often than
genes do (22.5% and 26.4%), meta-QTL less often (17.9%) and cloned genes least of all (9.2%), and QTL
intervals there are six times wider. This landscape explains most reported clustering: against a
gene-density-matched null, neither the co-location of QTL hotspots with cloned genes, nor the sharing of
hotspots between duplicated regions, nor the co-location of meta-QTL for different traits, including the
classical protein-oil antagonism, departs from chance, although 42 of 66 trait pairs and both
hotspot results are significant against the uniform null customary in the meta-QTL literature. The database is at
https://soybeanqtldb.org and every table can be downloaded.

## PLAIN LANGUAGE SUMMARY

Plant breeders improve soybean by selecting regions of the genome that affect traits such as yield, seed
oil or disease resistance. Thousands of such regions have been reported since 1990, but they are described
using different versions of the soybean genome, so anyone who wants to know what is known about one part
of a chromosome has to reconcile dozens of papers. SoybeanQTLdb puts them all on one version of the
genome and records how each conversion was made. We then asked what the whole collection shows. Half of
the soybean genome contains few genes and rarely recombines, which makes mapped regions there very wide;
reported regions pile up in exactly those parts of the genome. When this is taken into account, several
patterns that the literature treats as biological, such as different traits mapping to the same place,
turn out to be no more than expected. Combining studies does help: it narrows regions about fourfold and
moves them toward the gene-rich parts of the genome where known genes lie. The database lists, for every
region, the genes it contains and where each is active in the plant.

**Abbreviations:** BH, Benjamini-Hochberg; CI, confidence interval; FDR, false discovery rate; GWAS,
genome-wide association study; *K*~s~, synonymous substitutions per site; LIS, Legume Information System;
PGDD, Plant Genome Duplication Database; PVE, phenotypic variance explained; QTL, quantitative trait
locus; SCN, soybean cyst nematode; TPM, transcripts per million; WGD, whole-genome duplication.

---

## 1. INTRODUCTION

Soybean supplies more than a quarter of the world's edible oil and most of its high-protein animal feed
(Hartman et al., 2011). Its genome has been sequenced repeatedly to a high standard, beginning with
Williams 82 (Schmutz et al., 2010) and continuing with Zhonghuang 13 (Shen et al., 2018, 2019), the
three-assembly comparison of Valliyodan et al. (2019), a pangenome of 26 accessions (Liu et al., 2020) and
a gap-free assembly (Wang et al., 2023). Mapping has kept pace: QTL from biparental populations and
marker-trait associations from GWAS panels have been reported for essentially every trait of agronomic
interest.

This body of work is harder to use than its size suggests. SoyBase, the USDA-ARS community database,
curates QTL from the literature and remains the reference resource (Grant et al., 2010; Brown et al.,
2021), but much of its content is anchored to genetic maps rather than physical positions, and it indexes
part, not all, of the recent GWAS literature. SoyOmics reports loci on the Zhonghuang 13 assembly (Liu et
al., 2023), and the SSBP meta-GWAS atlas reports lead SNPs on a Williams 82 assembly produced at Nanjing
Agricultural University (Liu et al., 2026). Published meta-analyses work on the Soybean Consensus 4.0
genetic map (Van & McHale, 2017; Hwang & Lee, 2019; Chen et al., 2021; Kumar et al., 2022). Anyone asking
"what has been mapped to Gm18 between 1.5 and 1.8 Mb?" must therefore reconcile four coordinate systems,
and will still miss the loci that exist only in the supplementary tables of individual papers.

The response in wheat was a database that collects QTL across the literature (Singh et al., 2021, 2022).
We take that approach further here in two ways. First, every record is placed on one assembly, the
published coordinates are kept beside the converted ones, and the conversion method is recorded, so a user
can judge how far to trust a position. Second, we use the harmonised layer to ask what the corpus as a
whole shows about soybean trait architecture.

That second question needs care. Soybean, like other large-genome crops, has extensive pericentromeric
regions that are gene-poor and recombine rarely (Schmutz et al., 2010), and mapping resolution follows
recombination. Any test that compares mapped loci with randomly chosen positions therefore compares them
with a null that ignores the single strongest determinant of where loci can be mapped at all. Meta-QTL
studies routinely report that QTL for different traits cluster, that hotspots coincide with cloned genes,
or that duplicated regions share QTL, on exactly that comparison. We repeat those tests here against both
the customary uniform null and a null matched on gene density, and the two disagree.

## 2. MATERIALS AND METHODS

### 2.1 Sources and curation

Records were compiled from five kinds of source. (i) The SoyBase QTL and GWAS collections were taken from
the Legume Information System datastore (Dash et al., 2016; Berendzen et al., 2021), which publishes them
as GFF3 with their genetic maps. (ii) SoyOmics QTL and GWAS tables (Liu et al., 2023) were taken from the
project's download pages. (iii) Lead SNPs and QTL regions of the SSBP meta-GWAS atlas were taken from the
platform's QTL atlas (Liu et al., 2026). (iv) Five published soybean meta-analyses were curated by hand,
both for their meta-QTL and for the input QTL they list, so that their source studies enter the database as
records in their own right. (v) The primary literature was screened systematically: a Europe PMC query over
titles and abstracts for soybean mapping terms returned 2,215 studies, of which 943 are open access in
PubMed Central.

For the open-access set, full text and supplementary files were downloaded and every table in the JATS
full text and in the Word, Excel and PDF supplements was parsed. A table was accepted as a locus table when
its columns could be mapped to a locus name or marker together with a chromosome and a position. Rows were
converted to the common schema, traits were harmonised against the trait vocabulary, and the table, sheet
and row number of each value were kept in an `evidence_locator` field, so every machine-extracted value can
be traced to the cell it came from. Rows were kept only when they reported a LOD of at least 2.5 or a
*P* value of at most 1 × 10^-4^, or were named QTL in a table of at most 500 rows that reported no
statistic; association rows were clumped to one lead SNP per paper, trait and chromosome within 500 kb;
tables of epistatic pairs and gene lists were dropped. Papers already represented by a curated source were
skipped, so no study is counted twice. Records recovered this way are labelled "Literature (auto)" and
flagged `machine-extracted`, and they are counted separately throughout. This yielded 5,461 loci from 181
papers.

Traits were mapped to 16 categories through a controlled vocabulary of 1,174 trait strings; the string as
published is kept in `trait_original`.

### 2.2 Placement on Wm82.a4

Williams 82 assembly 4 (Wm82.gnm4, gene models Wm82.a4.v1) is the reference throughout, and the method used
is recorded for every record.

*Markers.* Flanking or peak markers were looked up in the LIS marker sets, which give Wm82.a4 coordinates.
Two flanking markers give the interval between them; one marker gives its position.

*Assembly conversion.* Wm82.a1, Wm82.a2 and Zhonghuang 13 v2 chromosomes were aligned to the corresponding
Wm82.a4 chromosome with minimap2 (Li, 2018), preset `asm5` for the Williams 82 assemblies and `asm10` for
Zhonghuang 13, and positions were lifted by walking the CIGAR string. Intervals whose ends fall on
different chromosomes, or whose size changes by more than fivefold, are flagged rather than forced. SSBP
positions, reported on the Nanjing Williams 82 assembly, were converted by interpolation between gene
anchors whose identifiers correspond between the two annotations.

Many papers give base-pair positions without naming the assembly. We therefore scanned each paper's full
text for assembly names (Wm82.a1/a2/a4, Wm82.gnm1/2/4, the Phytozome releases Gmax_109, Gmax_275 and
Gmax_508, Zhonghuang 13) and for gene-identifier style, which distinguishes assembly 1 (Glyma01g01234) from
later assemblies (Glyma.01G012340). A paper was assigned an assembly only when one was named unambiguously,
or when assembly-1 identifiers were used and no other assembly was named; the sentence the evidence came
from is stored with the assignment. Of 589 papers, 292 could be assigned this way (174 a2, 87 a1, 21 a4,
10 Zhonghuang 13).

*Genetic positions.* Records published only in centimorgans were placed by linear interpolation between
the flanking markers of their map (GmComposite1999, GmComposite2003 or Soybean Consensus 4.0) after those
markers had been placed physically. These placements are marked approximate.

### 2.3 QTL hotspots

The genome was divided into 1-Mb windows and the number of independent studies mapping a record to each
window was counted, a study contributing at most once per window. The null was built by permutation: each
study kept its number of occupied windows, placed uniformly at random, for 1,000 permutations. Window
*P* values were adjusted by the Benjamini-Hochberg procedure (Benjamini & Hochberg, 1995) at a false
discovery rate of 0.01, and adjacent significant windows were merged into one hotspot.

### 2.4 Genome-wide physical meta-analysis

Published soybean meta-analyses each cover one trait group on a genetic map. We instead ran one analysis
per trait category over all placed records, on the physical map. Records of one study within 2 Mb of each
other were merged into a single observation, so that repeated trials, environments or models of a paper
count once. Each observation is a position with a variance: for an interval, (half-width / 1.96)^2^, using
the narrowest interval that study reports at the locus; for a point, such as a GWAS lead SNP, a standard
deviation of 500 kb. Intervals wider than 20 Mb were excluded. Observations were clustered per chromosome,
a gap of more than 10 Mb starting a new cluster, and within each cluster the Goffinet and Gerber (2000)
mixture model with known variances was fitted by expectation-maximisation for *k* = 1 to 12 components,
*k* chosen by the Bayesian information criterion. A component was reported only when at least three
independent studies supported it, and its confidence interval is
*μ* ± 1.96 (Σ 1/*var~i~*)^-1/2^ over its members (Goffinet & Gerber, 2000), with a floor of 100 kb.

### 2.5 The genomic landscape and the choice of null

Gene density was counted in 1-Mb windows from the Wm82.a4 annotation (85,993 genes on the 20
chromosomes). Windows at or below the median density, 55 genes per Mb, are called gene-poor; they are
50.1% of the genome and hold 13.8% of genes, and correspond to the pericentromeric regions described by
Schmutz et al. (2010).

Enrichment tests are reported against two nulls. The *uniform* null places intervals of the observed sizes
at random, in proportion to chromosome length, and is the null customary in the meta-QTL literature. The
*matched* null replaces each observed interval with a random interval of the same width whose gene density
falls in the same decile of the genome-wide distribution, so the comparison asks whether loci are special
given where genes are. For tests among meta-QTL, the matched null instead shuffles trait labels over the
observed meta-QTL positions, which holds the landscape exactly fixed. Empirical *P* values are
(1 + permutations as extreme as the observation) / (1 + permutations), with 2,000 permutations except where
the statistic is costly (200-300). Where several pairs were tested, *P* values were adjusted by the
Benjamini-Hochberg procedure.

### 2.6 Expression and candidate ranking

Expression comes from the JGI Plant Gene Atlas (Sreedasyam et al., 2023) as served for Wm82.a4 by the LIS
datastore: 199 RNA-seq samples in 29 tissues, grouped as root, nodule, shoot, leaf, flower and seed, for
46,935 genes, of which 43,026 are expressed somewhere. For every QTL, meta-QTL or hotspot interval, each
gene scores one point for each of four kinds of evidence: at least 2 TPM in the tissues where the trait is
formed; at least twice the mean of the other tissue groups there; an annotation matching the trait's
keyword set; and prior proposal as a candidate by any study in the database. Trait-to-tissue and
trait-to-keyword rules are listed in Supplementary Table S3. Cloned genes are the 269 soybean genes with
curated gene-function records in the LIS datastore, of which 262 could be placed.

Paralogous blocks within the soybean genome were taken from the MCScanX self-synteny of Wm82.a4 in PGDD 2.0
(Sharma et al., 2026), with the synonymous substitution rate (*K*~s~) of each anchor pair; blocks were
assigned to the *Glycine* WGD (median *K*~s~ < 0.3) or the earlier legume WGD (0.3-1.0).

### 2.7 Implementation

The site is a static React application (TypeScript, Vite, Tailwind CSS) that loads the data tables in the
browser, so the whole database is the set of files the site itself reads and can be downloaded as such.
Gene cards query the PGDD 2.0 application programming interface for collinear blocks, microsynteny and
pangenome membership. `rebuild_all.sh` regenerates every table from the raw sources.

## 3. RESULTS

### 3.1 Content

SoybeanQTLdb holds 16,661 QTL and GWAS associations (7,674 QTL and 8,987 GWAS associations) from 568
publications dated 1990 to 2026, with 457 published meta-QTL, 8,685 marker positions on 26 genetic maps,
449 loci reported for more than one trait category within a study, and 269 cloned genes (Figure 2). A
catalogue of 1,888 soybean mapping publications accompanies the records. Phenotypic variance explained is
given for 3,963 records and a LOD score for 4,166; 9,417 records carry at least one marker. Of the 568
publications that contribute records, 539 have a DOI and are the unit of analysis in everything that
follows.

The sources are complementary rather than redundant (Figure 2b). SoyBase contributes 5,455 records from 327
studies, the recovered literature 5,947 from 192, SSBP 4,190, SoyOmics 1,069 from 23, and the published
meta-analyses 457. Only eight studies are shared between SoyBase and another source. Three hundred and
nineteen studies are in SoyBase alone and 191 enter the database only through the recovered literature,
which is to say that parsing supplementary tables raised the number of independent studies by 55% over what
the curated sources supply.

Trait coverage follows the breeding priorities of the crop: plant morphology (1,994 records), seed oil and
fatty acids (1,990), seed size and weight (1,275), seed protein and amino acids (1,093), phenology and
maturity (1,083), fungal and oomycete resistance (1,029) and nematode resistance (882) are the largest
categories, while root and nodulation (259), insect resistance (100) and viral and bacterial resistance
(66) remain thin (Figure 2c).

Where a study reports an interval rather than a point, the median width on Wm82.a4 is 0.21 Mb across all
8,542 such records, and 0.99 Mb across the 4,085 biparental QTL among them. The remaining placed records
are points, most of them GWAS lead SNPs.

### 3.2 Positions and their evidence

Of the 17,118 records in the database, 16,763 (97.9%) carry a Wm82.a4 position. Marker lookups account for
5,738, assembly conversion for 9,327 (4,084 by gene anchors from the Nanjing assembly, and the rest lifted
from Wm82.a1, Wm82.a2 or Zhonghuang 13 by whole-genome alignment), direct publication on Wm82.a4 for 186,
and genetic-map interpolation for 606, which are marked approximate. A further 408 carry a warning that
their interval changed size on lifting or that only one flanking marker could be placed.

Reading the assembly out of the full text mattered. Of the 949 papers whose full text we hold, 452 name an
assembly unambiguously (251 Wm82.a2, 143 Wm82.a1, 32 Wm82.a4, 26 Zhonghuang 13). With those assignments and
the Wm82.a1 alignment, 1,298 machine-extracted loci are placed from Wm82.a1 positions that could not
previously be used at all, and the literature-derived records rise from 4,110 to 5,461. Published coordinates and assembly are retained in separate columns
throughout, and the conversion tables are published with the database, so any position can be rechecked and
a user who distrusts interpolated cM positions can exclude them with one filter.

### 3.3 Where soybean loci can be mapped

Half of the soybean genome (486 of 970 1-Mb windows, 50.1%) lies at or below the median gene density of 55
genes per Mb and holds 13.8% of the 85,993 annotated genes. Mapped loci are concentrated there well beyond
the share of genes: 22.5% of biparental QTL and 26.4% of GWAS associations fall in gene-poor windows
(Table 1; Figure 3a, b). Cloned genes, the loci whose causal gene is actually known, are the least
concentrated of all (9.2%).

The reason is visible in the interval widths. The median width of a biparental QTL interval is 0.77 Mb in
gene-rich windows and 4.76 Mb in gene-poor windows, a sixfold difference, which is what suppressed
recombination in pericentromeric regions predicts (Figure 3c). A wide interval covers more of the genome,
is counted in more windows and overlaps more other intervals, so gene-poor regions accumulate apparent
signal for a reason that has nothing to do with the traits.

Meta-analysis partly reverses this. Our meta-QTL fall in gene-poor windows 17.9% of the time and published
meta-QTL 11.7%, against 22.5% for the biparental QTL that go into them: combining independent studies moves
the inferred position back toward the gene-rich regions where the cloned genes are.

### 3.4 Genome-wide meta-QTL

The meta-analysis resolved 936 meta-QTL from 5,658 study-level observations across the 16 trait categories
(Table 2; Figure 4a, b; Supplementary Table S5). The median confidence interval is 345 kb (mean 527 kb,
range 87 kb to 3.1 Mb), about a third of the median biparental QTL interval, and narrow enough to list the
genes of a locus: the median interval holds 17 annotated genes. The largest categories are seed oil and
fatty acids (102 meta-QTL), plant morphology (100), seed protein and amino acids (95) and seed size and
weight (85); 186 come from the heterogeneous "Other" category and are reported but not interpreted.

Two things distinguish this analysis from published soybean meta-analyses. It is genome-wide and
all-trait rather than restricted to one trait group, and it works on physical positions, so GWAS
associations, which are most of the recent mapping output, enter the same model as biparental QTL instead
of being excluded for want of a map position.

### 3.5 Clustering, tested two ways

Three patterns that the QTL literature treats as biological were tested against both nulls (Table 4).

*Cloned genes in hotspots.* Twenty-eight of the 49 hotspots contain one of the 262 placed cloned genes, 58
genes in all. Against the uniform null the expectation is 12.5 (*P* = 0.0005); against the
gene-density-matched null it is 25.8 (*P* = 0.30).

*Hotspots on duplicated regions.* Forty-five hotspots have a paralogous partner that is itself a hotspot,
in 57 pairs. Against the uniform null the expectation is 22.8 (*P* = 0.0033); against the matched null it
is 42.8 (*P* = 0.29).

*Cloned genes in meta-QTL.* One hundred and forty-nine of the 926 meta-QTL intervals with annotated genes
contain a cloned gene, against 96.5 expected under the uniform null (*P* = 0.005) and 166.5 under the
matched null (*P* = 0.96).

The same contrast holds for co-location between traits, where the matched null shuffles trait labels over
the observed meta-QTL positions and so holds the landscape exactly fixed. Of the 66 pairs of trait
categories with at least ten meta-QTL each, 42 co-locate significantly more often than the uniform null
predicts; none departs from the label-shuffled null after Benjamini-Hochberg adjustment (smallest
*q* = 0.62), and the largest observed-to-expected ratio falls from 4.7 to 1.8 (Figure 3e; Supplementary
Table S7). The protein-oil antagonism, the most-discussed example in soybean, gives 25 co-located pairs of
protein and oil meta-QTL against 18.4 expected (*P* = 0.09). Meta-QTL for the same trait on paralogous
blocks of the two whole-genome duplications are likewise unremarkable: 132 such pairs against 128.3
expected (*P* = 0.39), 43 of them on blocks of the *Glycine* duplication and 69 on the older legume
duplication.

We take these results to mean that the clustering reported in this literature is, in soybean, largely a
property of where loci can be mapped rather than of which loci affect which traits. It does not follow that
pleiotropy is rare: *E* loci affecting both maturity and yield are well established, and our shortlist
recovers their gene family. It follows that genome-wide counts of co-located QTL are not evidence for
it.

### 3.6 Candidate genes

The strongest hotspot is a direct check on the whole pipeline. SHS001, at the top of Gm18, contains three
cloned genes, among them *GmSNAP18* and the Rhg1 amino acid transporter, the copy-number locus that
explains most of the soybean cyst nematode resistance used in United States breeding (Cook et al., 2012).
Nine further hotspots contain the cloned *E*-series and flowering genes (*GmE1*, *GmFT2a*, *GmFT2b*,
*GmGI*, *GmTof12*), and one contains *GmSHMT08*, the second major nematode-resistance gene.

Within meta-QTL intervals that contain a cloned gene, that gene ranks first among the interval's genes 22
times and in the top three 37 times, with a median rank of 12 out of a median 17 genes. The ranking is
therefore informative but not decisive on its own.

Forty-six meta-QTL that contain no cloned gene have a top-ranked gene supported by expression in the
trait's tissues, preferential expression there and a matching annotation (Table 4; Figure 4c;
Supplementary Table S6). Several are reassuring rather than novel, which is the point of listing them:
four phenology intervals are topped by CONSTANS-like zinc fingers (Glyma.07G020400, Glyma.12G074400,
Glyma.02G230800, Glyma.07G091400), the family behind the soybean *E* maturity loci; two further phenology
intervals and a yield interval on Gm16 are topped by *FLOWERING LOCUS T* homologues or MADS-box factors; a
seed-oil interval on Gm14 is topped by a glycerol-3-phosphate acyltransferase (Glyma.14G167300), the
committed step of glycerolipid assembly; and an abiotic-stress interval on Gm03 by alcohol dehydrogenase 1
(Glyma.03G168700), the classical marker of flooding tolerance. That the method recovers the right gene
family at loci whose biology is known, without being told, is the argument for taking the rest seriously.

Others are offered as hypotheses. A 100-kb interval on Gm06 supported by ten studies of fungal and oomycete
resistance is topped by a pleiotropic drug resistance ABC transporter (Glyma.06G071800), a family
implicated in the export of antifungal compounds. A morphology interval on Gm16 supported by thirteen
studies is topped by auxin response factor 9 (Glyma.16G023600). Two seed size intervals, on Gm06 and Gm17,
are topped by expansin-like cell wall proteins (Glyma.06G195000, Glyma.17G101400), and two yield intervals
by gibberellin-regulated family proteins (Glyma.18G259400, Glyma.02G191950).

### 3.7 The database

The site offers a free-text and multi-criterion search over every record, a region search that answers
"what maps here?" for a locus, an interval or a gene identifier, circular and linear genome views, a
linkage-map viewer for the records placed through cM positions, pages for hotspots, meta-QTL, cloned genes
and candidate genes, a Manhattan view of the association records, an assembly-conversion tool built on the
same alignments used for the records, and a gene card that shows expression across the 29 tissues and loads
collinear blocks, microsynteny and pangenome membership live from PGDD 2.0. Every table is downloadable as
CSV, and the download manifest lists the 12 files, their columns and their provenance.

## 4. DISCUSSION

### 4.1 What harmonisation buys

Placing every record on one assembly is laborious, and the obvious benefit, that a region query returns
everything mapped there, is only part of the return. Two further benefits emerged.

The first is coverage. Recovering loci from supplementary tables added 191 studies that no current database
indexes, a 55% increase in the number of independent studies, and these are recent studies: the open-access
mapping literature of the past decade is overwhelmingly GWAS, reported in supplementary spreadsheets rather
than in curated collections. Any analysis that counts independent studies, including every hotspot and
meta-QTL analysis, is sensitive to this gap. We therefore keep machine-extracted records flagged and
traceable to the cell they came from, rather than mixing them silently into the curated set.

The second is that conversion makes its own uncertainty visible. Recording the method for each position
shows that only 186 of the 16,763 placed records were published on the current assembly, and that 606
depend on interpolation through a genetic map. Most compilations present positions without this distinction, which
invites users to treat a marker-anchored interval and a cM interpolation as equivalent evidence.

### 4.2 The landscape is the main confounder

Half of the soybean genome is gene-poor, recombines rarely and holds an eighth of its genes, and QTL
intervals there are six times wider than in the gene-rich arms. Mapped loci accumulate in those regions for
reasons of genetics rather than biology, and any test that compares them with uniformly placed intervals
inherits that bias. The size of the effect surprised us: 42 of 66 trait pairs co-locate significantly under
the uniform null and none under a null that holds the landscape fixed, and the two enrichment results we
would most have liked to report, cloned genes in hotspots and QTL sharing between duplicated regions, both
dissolve the same way.

This is not an argument against meta-analysis. Meta-analysis is what moves the inferred positions back
toward the genes: meta-QTL fall in gene-poor windows 17.9% of the time against 22.5% for the QTL that go
into them, and the cloned genes, which mark loci that were eventually resolved, fall there least of all
(9.2%). Nor is it an argument that soybean QTL never share loci. It is an argument that the comparison
customary in the field cannot distinguish the two, and that papers reporting QTL clusters, trait hotspots or
duplicated QTL should state which null they used. We report both so that our own results can be compared
with the published ones on their own terms.

A caveat applies to our own test in the other direction. The matched null conditions on gene density, which
is correlated with the thing we are testing for: if duplicated regions genuinely share QTL and are also
gene-rich, the matched null absorbs part of the signal. The honest summary is that the data do not
distinguish the two explanations, not that the biological one is excluded.

### 4.3 Candidate genes

Of the meta-QTL intervals that contain a cloned gene, the ranking puts that gene first in 22 and in the top
three in 37, from intervals that hold a median of 17 genes. That is useful for shortlisting and not
sufficient for identification, which is why the shortlist of 46 requires expression in the trait's tissues,
preferential expression there and a matching annotation to agree, and why we list known genes
(CONSTANS-like at maturity loci, glycerol-3-phosphate acyltransferase at a seed-oil locus, alcohol
dehydrogenase at a flooding-tolerance locus) beside the new suggestions. A reader can see what the ranking
does when the answer is known.

### 4.4 Limitations

Machine extraction recovers only open-access papers, and only tables whose columns can be interpreted; the
records it produces are flagged and have not been read against their source by a curator. The meta-analysis
assumes that an interval's half-width is a 1.96 standard-deviation bound, which is generous for intervals
reported as LOD-1 support intervals and conservative for Bayesian credible intervals. GWAS lead SNPs are
given a fixed 500-kb standard deviation, which ignores the fact that linkage disequilibrium decays far more
slowly in pericentromeric regions, so meta-QTL there are narrower than they should be. Trait categories are
broad, and a category such as "plant morphology" mixes traits with different genetics. Finally, the
positions depend on the alignments: an interval that crosses a structural difference between assemblies is
flagged but not corrected.

## 5. CONCLUSION

SoybeanQTLdb puts three decades of soybean QTL and GWAS results on one assembly with the evidence for every
position, adds 191 studies that no current database indexes, and resolves 936 meta-QTL with a median
interval of 345 kb. Used on the resulting corpus, the tests that the field applies to show clustering of
QTL give a clear answer under the customary uniform null and a different one under a null matched on gene
density, and the second is the one to believe: in soybean, where loci can be mapped explains most of the
apparent structure. The practical use of the database is narrower and more reliable than that structure
would suggest: a region query that returns everything mapped to a locus, a meta-QTL interval short enough to
list its genes, and a ranked shortlist within it.

## DATA AVAILABILITY STATEMENT

The database is at https://soybeanqtldb.org. Every table described here can be downloaded from the
Downloads page as CSV, including the records, the meta-QTL, the hotspots, the cloned genes, the ranked
candidate genes, the genetic maps and the assembly-conversion tables. The code that builds the database
from its raw sources, including every script named in the Methods, is at
https://github.com/ank-man/SoybeanQTLdb. Source data were obtained from the Legume Information System
datastore (https://data.legumeinfo.org), SoyBase (https://www.soybase.org), SoyOmics
(https://ngdc.cncb.ac.cn/soyomics/), SSBP (https://biotec2.njau.edu.cn/ssbp/), Europe PMC
(https://europepmc.org) and PGDD 2.0 (https://chibba.agtec.uga.edu).

## AUTHOR CONTRIBUTIONS

**Ankush Sharma:** Conceptualization; data curation; formal analysis; methodology; software; visualization;
writing - original draft. **[co-authors]:** [to be completed]. **Andrew H. Paterson:** Funding acquisition;
resources; supervision; writing - review and editing.

## ACKNOWLEDGEMENTS

[to be completed]

## CONFLICT OF INTEREST STATEMENT

The authors declare no conflicts of interest.


## FIGURE LEGENDS

**Figure 1.** SoybeanQTLdb. (a) Home page, with the record counts computed from the current data. (b) A
region query, Gm18:1.5-1.8 Mb: the records that overlap it, the hotspot it falls in, links to synteny in
PGDD 2.0, and a link to the ranked genes. (c) The hotspots page: all 20 chromosomes with the hotspots
marked, and the profile of independent studies per 1-Mb window for the chosen chromosome, with the
significance threshold. (d) The genes of the Rhg1 interval ranked for nematode resistance; the
alpha-SNAP Glyma.18G022500 is first.

**Figure 2.** What the database holds. (a) Records per 1-Mb window along the 20 chromosomes (colour), with
the 49 QTL hotspots above each chromosome, the gene-poor windows marked below it, and the 262 placed cloned
genes as triangles. (b) Records by source and record type, with the number of independent studies each
source contributes. (c) Records by trait category.

**Figure 3.** The genomic landscape, and why the null matters. (a) Gene density and record density along
Gm06: records peak where genes are sparse. (b) Share of each class of locus falling in gene-poor windows;
the dashed line is the share of the genome those windows occupy. (c) Median width of a biparental QTL
interval in gene-rich and gene-poor windows. (d) Three enrichment tests, as the ratio of observed to
expected, under the uniform null and under the gene-density-matched null. (e) The same contrast for the 66
pairs of trait categories: 42 pairs co-locate significantly under the uniform null, none under the null
that shuffles trait labels over the observed meta-QTL positions.

**Figure 4.** Meta-analysis. (a) Width of the 936 meta-QTL confidence intervals against the biparental QTL
intervals that go into them. (b) Meta-QTL per trait category. (c) The best-supported candidate genes at
meta-QTL that contain no cloned gene: the interval, the number of independent studies behind it and the
top-ranked gene.


## TABLES

**Table 1.** Where each class of locus falls in the soybean genome. Gene-poor windows are the 1-Mb
windows at or below the median gene density (55 genes per Mb); they are 50.1% of the genome and hold
13.8% of genes.

| Class of locus | n | In gene-poor windows | % |
|---|---:|---:|---:|
| Genes (Wm82.a4 annotation) | 85,993 | 11,895 | 13.8 |
| QTL, biparental | 7,550 | 1,695 | 22.5 |
| GWAS associations | 8,754 | 2,314 | 26.4 |
| Meta-QTL (this study) | 936 | 168 | 17.9 |
| Meta-QTL (published) | 427 | 50 | 11.7 |
| Cloned genes | 262 | 24 | 9.2 |

Median width of a biparental QTL interval: 0.77 Mb in gene-rich windows
(n = 3,000) and 4.76 Mb in gene-poor windows
(n = 1,085).

**Table 2.** Meta-QTL by trait category. Each meta-QTL is supported by at least three independent
studies; the confidence interval is that of Goffinet and Gerber (2000), with a floor of 100 kb.

| Trait category | Meta-QTL | Observations | Median CI (kb) | Median studies | Narrowest (kb) |
|---|---:|---:|---:|---:|---:|
| Seed oil and fatty acids | 102 | 594 | 412 | 4 | 87 |
| Plant morphology | 100 | 617 | 127 | 5 | 100 |
| Seed protein and amino acids | 95 | 433 | 336 | 4 | 94 |
| Seed size and weight | 85 | 431 | 500 | 4 | 100 |
| Phenology and maturity | 60 | 284 | 622 | 4 | 100 |
| Yield | 60 | 273 | 359 | 4 | 100 |
| Fungal and oomycete resistance | 58 | 281 | 220 | 4 | 100 |
| Seed composition (other) | 52 | 214 | 676 | 4 | 100 |
| Abiotic stress tolerance | 40 | 179 | 100 | 4 | 100 |
| Nematode resistance | 39 | 228 | 100 | 3 | 100 |
| Physiology | 31 | 114 | 980 | 3 | 100 |
| Seed appearance | 14 | 53 | 100 | 3 | 100 |
| Root and nodulation | 7 | 24 | 615 | 3 | 100 |
| Insect resistance | 6 | 24 | 203 | 4 | 100 |
| Viral and bacterial resistance | 1 | 3 | 100 | 3 | 100 |
| Other | 186 | 1,906 | 506 | 9 | 100 |
| **All** | **936** | **5,658** | **345** | | **87** |

**Table 3.** The same tests under the null customary in the meta-QTL literature (intervals placed
uniformly at random) and under a null that holds the genomic landscape fixed (random intervals matched on
gene density; for tests among meta-QTL, the trait labels are shuffled over the observed positions).

| Test | Observed | Uniform null | *P* | Matched null | *P* |
|---|---:|---:|---:|---:|---:|
| Hotspots containing a cloned gene | 28 of 49 | 12.5 | 0.0005 | 25.8 | 0.3048 |
| Hotspots paired on paralogous blocks | 45 of 49 | 22.8 | 0.0033 | 42.8 | 0.289 |
| Meta-QTL containing a cloned gene | 149 of 926 | 96.5 | 0.005 | 166.5 | 0.9602 |
| Trait pairs co-locating (of 66) | — | — | 42 significant | — | 0 significant |
| Protein and oil meta-QTL co-located | 25 | — | — | 18.4 | 0.0875 |
| Same-trait meta-QTL on paralogous blocks | 132 | — | — | 128.3 | 0.3881 |

**Table 4.** Candidate genes at meta-QTL that contain no cloned gene. The top-ranked gene of the
interval is shown where it is expressed in the trait's tissues, preferentially expressed there and carries
an annotation matching the trait. The 15 best-supported of 45 are listed; the rest are in Supplementary
Table S6.

| Meta-QTL | Interval | Trait category | Studies | Genes | Top-ranked gene | TPM | Annotation |
|---|---|---|---:|---:|---|---:|---|
| MQ0497 | Gm16:2.18-2.28 Mb | Plant morphology | 13 | 8 | Glyma.16G023600 | 69.3 | auxin response factor 9 |
| MQ0052 | Gm06:5.38-5.48 Mb | Fungal and oomycete resistance | 10 | 13 | Glyma.06G071800 | 9.2 | pleiotropic drug resistance 12 |
| MQ0009 | Gm03:39.31-39.52 Mb | Abiotic stress tolerance | 9 | 22 | Glyma.03G168700 | 87.9 | alcohol dehydrogenase 1 |
| MQ0010 | Gm03:42.12-42.22 Mb | Abiotic stress tolerance | 7 | 13 | Glyma.03G201000 | 206.9 | protein YLS9 [Glycine max] |
| MQ0704 | Gm03:2.86-2.96 Mb | Seed protein and amino acids | 7 | 9 | Glyma.03G026975 | 28.3 | non-specific lipid-transfer protein 1-like [Glycine max] |
| MQ0809 | Gm06:16.63-17.41 Mb | Seed size and weight | 7 | 49 | Glyma.06G195000 | 24.7 | Cell wall protein Exp4 n=1 Tax=Mirabilis jalapa RepID=Q84L |
| MQ0661 | Gm14:41.78-42.37 Mb | Seed oil and fatty acids | 6 | 12 | Glyma.14G167300 | 2.7 | glycerol-3-phosphate acyltransferase 3 |
| MQ0858 | Gm17:7.92-8.24 Mb | Seed size and weight | 6 | 38 | Glyma.17G101400 | 19.5 | Cell wall protein Exp1 n=1 Tax=Mirabilis jalapa RepID=Q84L |
| MQ0930 | Gm18:54.74-54.89 Mb | Yield | 6 | 9 | Glyma.18G259400 | 1866.0 | Gibberellin-regulated family protein |
| MQ0005 | Gm02:12.22-13.28 Mb | Abiotic stress tolerance | 5 | 50 | Glyma.02G129500 | 10.4 | putative phospholipid-transporting ATPase 9-like isoform X |
| MQ0074 | Gm13:31.23-31.61 Mb | Fungal and oomycete resistance | 5 | 39 | Glyma.13G204300 | 32.0 | receptor-like protein kinase 2 |
| MQ0097 | Gm20:2.01-2.11 Mb | Fungal and oomycete resistance | 5 | 11 | Glyma.20G020200 | 4.2 | disease resistance protein (TIR-NBS-LRR class), putative |
| MQ0140 | Gm18:53.65-54.23 Mb | Nematode resistance | 5 | 61 | Glyma.18G249700 | 6.4 | LRR receptor-like kinase family protein |
| MQ0351 | Gm07:1.60-2.48 Mb | Phenology and maturity | 5 | 103 | Glyma.07G020400 | 3.2 | zinc finger protein CONSTANS-like isoform X2 [Glycine max] |
| MQ0366 | Gm12:5.51-5.61 Mb | Phenology and maturity | 5 | 7 | Glyma.12G074400 | 3.4 | zinc finger protein CONSTANS-LIKE 9-like isoform X2 [Glyci |


## SUPPLEMENTARY MATERIAL

- **Table S1.** Every record, with its published and converted coordinates, the placement method and the
  source (qtl.csv).
- **Table S2.** The publication catalogue: 1,888 soybean mapping papers screened, with the number of
  records each contributes.
- **Table S3.** Trait categories, the tissues that count for each and the annotation keywords used in the
  gene ranking.
- **Table S4.** The 49 QTL hotspots, with the studies, records and traits behind each, the cloned genes
  they contain and their paralogous partners.
- **Table S5.** The 936 meta-QTL, with their confidence intervals, member observations and source studies.
- **Table S6.** The 46 candidate genes shortlisted at meta-QTL with no cloned gene.
- **Table S7.** Co-location of meta-QTL for every pair of trait categories, under both nulls.
- **Figure S1.** Hotspot profiles for all 20 chromosomes.


## REFERENCES

Benjamini, Y., & Hochberg, Y. (1995). Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. *Journal of the Royal Statistical Society Series B: Statistical Methodology*, 57(1), 289-300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

Berendzen, J., Brown, A. V., Cameron, C. T., Campbell, J. D., Cleary, A. M., Dash, S., Hokin, S., Huang, W., Kalberer, S. R., Nelson, R. T., Redsun, S., Weeks, N. T., Wilkey, A., Farmer, A. D., & Cannon, S. B. (2021). The legume information system and associated online genomic resources. *Legume Science*, 3(3), Article e74. https://doi.org/10.1002/leg3.74

Brown, A. V., Conners, S. I., Huang, W., Wilkey, A. P., Grant, D., Weeks, N. T., Cannon, S. B., Graham, M. A., & Nelson, R. T. (2021). A new decade and new data at SoyBase, the USDA-ARS soybean genetics and genomics database. *Nucleic Acids Research*, 49(D1), D1496-D1501. https://doi.org/10.1093/nar/gkaa1107

Chen, H., Pan, X., Wang, F., Liu, C., Wang, X., Li, Y., & Zhang, Q. (2021). Novel QTL and Meta-QTL Mapping for Major Quality Traits in Soybean. *Frontiers in Plant Science*, 12, Article 774270. https://doi.org/10.3389/fpls.2021.774270

Cook, D. E., Lee, T. G., Guo, X., Melito, S., Wang, K., Bayless, A. M., Wang, J., Hughes, T. J., Willis, D. K., Clemente, T. E., Diers, B. W., Jiang, J., Hudson, M. E., & Bent, A. F. (2012). Copy Number Variation of Multiple Genes at Rhg1 Mediates Nematode Resistance in Soybean. *Science*, 338(6111), 1206-1209. https://doi.org/10.1126/science.1228746

Dash, S., Campbell, J. D., Cannon, E. K., Cleary, A. M., Huang, W., Kalberer, S. R., Karingula, V., Rice, A. G., Singh, J., Umale, P. E., Weeks, N. T., Wilkey, A. P., Farmer, A. D., & Cannon, S. B. (2016). Legume information system (LegumeInfo.org): a key component of a set of federated data resources for the legume family. *Nucleic Acids Research*, 44(D1), D1181-D1188. https://doi.org/10.1093/nar/gkv1159

Goffinet, B., & Gerber, S. (2000). Quantitative Trait Loci: A Meta-analysis. *Genetics*, 155(1), 463-473. https://doi.org/10.1093/genetics/155.1.463

Grant, D., Nelson, R. T., Cannon, S. B., & Shoemaker, R. C. (2010). SoyBase, the USDA-ARS soybean genetics and genomics database. *Nucleic Acids Research*, 38(suppl_1), D843-D846. https://doi.org/10.1093/nar/gkp798

Hartman, G. L., West, E. D., & Herman, T. K. (2011). Crops that feed the World 2. Soybean—worldwide production, use, and constraints caused by pathogens and pests. *Food Security*, 3(1), 5-17. https://doi.org/10.1007/s12571-010-0108-x

Hwang, S., & Lee, T. G. (2019). Integration of lodging resistance QTL in soybean. *Scientific Reports*, 9(1), Article 6540. https://doi.org/10.1038/s41598-019-42965-6

Kantartzi, S. K. (2026). Meta-QTL Analysis Reveals Consensus Genomic Regions and Candidate Genes for Resistance to Sudden Death Syndrome in Soybean. *Plants*, 15(17), 2691. https://doi.org/10.3390/plants15172691

Kumar, V., Goyal, V., Mandlik, R., Kumawat, S., Sudhakaran, S., Padalkar, G., Rana, N., Deshmukh, R., Roy, J., Sharma, T. R., & Sonah, H. (2022). Pinpointing Genomic Regions and Candidate Genes Associated with Seed Oil and Protein Content in Soybean through an Integrative Transcriptomic and QTL Meta-Analysis. *Cells*, 12(1), 97. https://doi.org/10.3390/cells12010097

Lee, T. H., Tang, H., Wang, X., & Paterson, A. H. (2012). PGDD: a database of gene and genome duplication in plants. *Nucleic Acids Research*, 41(D1), D1152-D1158. https://doi.org/10.1093/nar/gks1104

Li, H. (2018). Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics*, 34(18), 3094-3100. https://doi.org/10.1093/bioinformatics/bty191

Liu, J., Ye, X., Cheng, J., Fang, L., Huang, W., Zhu, Y., Wang, X., & Dou, D. (2026). SSBP: A soybean smart breeding platform integrating with a meta-GWAS-based pleiotropy-aware QTL atlas. *Molecular Plant*, 19(6), 1125-1128. https://doi.org/10.1016/j.molp.2026.04.001

Liu, Y., Du, H., Li, P., Shen, Y., Peng, H., Liu, S., Zhou, G. A., Zhang, H., Liu, Z., Shi, M., Huang, X., Li, Y., Zhang, M., Wang, Z., Zhu, B., Han, B., Liang, C., & Tian, Z. (2020). Pan-Genome of Wild and Cultivated Soybeans. *Cell*, 182(1), 162-176.e13. https://doi.org/10.1016/j.cell.2020.05.023

Liu, Y., Zhang, Y., Liu, X., Shen, Y., Tian, D., Yang, X., Liu, S., Ni, L., Zhang, Z., Song, S., & Tian, Z. (2023). SoyOmics: A deeply integrated database on soybean multi-omics. *Molecular Plant*, 16(5), 794-797. https://doi.org/10.1016/j.molp.2023.03.011

Schmutz, J., Cannon, S. B., Schlueter, J., Ma, J., Mitros, T., Nelson, W., Hyten, D. L., Song, Q., Thelen, J. J., Cheng, J., Xu, D., Hellsten, U., May, G. D., Yu, Y., Sakurai, T., Umezawa, T., Bhattacharyya, M. K., Sandhu, D., Valliyodan, B., ..., & Jackson, S. A. (2010). Genome sequence of the palaeopolyploid soybean. *Nature*, 463(7278), 178-183. https://doi.org/10.1038/nature08670

Sharma, A., Bowers, J. E., Lee, T. h., Xu, M., Kaur, R., Kissinger, J. C., Qiao, X., Chee, P. W., & Paterson, A. H. (2026). PGDD 2.0: Plant Genome Duplication Database with updated content and tools. *Nucleic Acids Research*, 54(D1), D1753-D1760. https://doi.org/10.1093/nar/gkaf1287

Sharma, A., Xu, M., Vitrakoti, D., Patel, J. D., Chee, P. W., & Paterson, A. H. (2025). Genetic basis and role of exotic accessions in cultivated cotton fiber quality improvement. *Theoretical and Applied Genetics*, 138(10), Article 260. https://doi.org/10.1007/s00122-025-05043-2

Shen, Y., Du, H., Liu, Y., Ni, L., Wang, Z., Liang, C., & Tian, Z. (2019). Update soybean Zhonghuang 13 genome to a golden reference. *Science China Life Sciences*, 62(9), 1257-1260. https://doi.org/10.1007/s11427-019-9822-2

Shen, Y., Liu, J., Geng, H., Zhang, J., Liu, Y., Zhang, H., Xing, S., Du, J., Ma, S., & Tian, Z. (2018). De novo assembly of a Chinese soybean genome. *Science China Life Sciences*, 61(8), 871-884. https://doi.org/10.1007/s11427-018-9360-0

Singh, K., Batra, R., Sharma, S., Saripalli, G., Gautam, T., Singh, R., Pal, S., Malik, P., Kumar, M., Jan, I., Singh, S., Kumar, D., Pundir, S., Chaturvedi, D., Verma, A., Rani, A., Kumar, A., Sharma, H., Chaudhary, J., ..., & Gupta, P. K. (2021). WheatQTLdb: a QTL database for wheat. *Molecular Genetics and Genomics*, 296(5), 1051-1056. https://doi.org/10.1007/s00438-021-01796-9

Singh, K., Saini, D. K., Saripalli, G., Batra, R., Gautam, T., Singh, R., Pal, S., Kumar, M., Jan, I., Singh, S., Kumar, A., Sharma, H., Chaudhary, J., Kumar, K., Kumar, S., Singh, V. K., Singh, V. P., Kumar, D., Sharma, S., ..., & Gupta, P. K. (2022). WheatQTLdb V2.0: a supplement to the database for wheat QTL. *Molecular Breeding*, 42(10), Article 56. https://doi.org/10.1007/s11032-022-01329-1

Sreedasyam, A., Plott, C., Hossain, M. S., Lovell, J. T., Grimwood, J., Jenkins, J. W., Daum, C., Barry, K., Carlson, J., Shu, S., Phillips, J., Amirebrahimi, M., Zane, M., Wang, M., Goodstein, D., Haas, F. B., Hiss, M., Perroud, P. F., Jawdy, S. S., ..., & Schmutz, J. (2023). JGI Plant Gene Atlas: an updateable transcriptome resource to improve functional gene descriptions across the plant kingdom. *Nucleic Acids Research*, 51(16), 8383-8401. https://doi.org/10.1093/nar/gkad616

Valliyodan, B., Cannon, S. B., Bayer, P. E., Shu, S., Brown, A. V., Ren, L., Jenkins, J., Chung, C. Y., Chan, T., Daum, C. G., Plott, C., Hastie, A., Baruch, K., Barry, K. W., Huang, W., Patil, G., Varshney, R. K., Hu, H., Batley, J., ..., & Nguyen, H. T. (2019). Construction and comparison of three reference‐quality genome assemblies for soybean. *The Plant Journal*, 100(5), 1066-1082. https://doi.org/10.1111/tpj.14500

Van, K., & McHale, L. (2017). Meta-Analyses of QTLs Associated with Protein and Oil Contents and Compositions in Soybean [Glycine max (L.) Merr.] Seed. *International Journal of Molecular Sciences*, 18(6), 1180. https://doi.org/10.3390/ijms18061180

Wang, L., Zhang, M., Li, M., Jiang, X., Jiao, W., & Song, Q. (2023). A telomere-to-telomere gap-free assembly of soybean genome. *Molecular Plant*, 16(11), 1711-1714. https://doi.org/10.1016/j.molp.2023.08.012
