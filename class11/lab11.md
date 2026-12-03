# Lab 11: Alphafold Analysis
Julia Chon (200096129)

- [1. HIV-PR Monomer](#1-hiv-pr-monomer)
  - [Read the AF models](#read-the-af-models)
  - [RMSD](#rmsd)
  - [RMSF](#rmsf)
  - [Residue Conservation](#residue-conservation)
  - [pLDDT & PAE score plots](#plddt--pae-score-plots)
- [2. HIV-PR Dimer](#2-hiv-pr-dimer)
  - [Read the AF models](#read-the-af-models-1)
  - [RMSD](#rmsd-1)
  - [RMSF](#rmsf-1)
  - [Residue Conservation](#residue-conservation-1)
  - [pLDDT & PAE score plots](#plddt--pae-score-plots-1)
- [3. Find a gene protein](#3-find-a-gene-protein)
  - [Read the AF models](#read-the-af-models-2)
  - [RMSD](#rmsd-2)
  - [RMSF](#rmsf-2)
  - [Residue Conservation](#residue-conservation-2)
  - [pLDDT & PAE score plots](#plddt--pae-score-plots-2)

We ran 3 Alphafold2 predictions:

- HIV-PR_monomer
- HIV-PR_dimer
- My Find-A-Gene protein sequence

Here we analyze the resulting models and make some diagnostic plots that
inform on models reliability.

## 1. HIV-PR Monomer

### Read the AF models

``` r
pdb_files <- list.files(path="HIV_monomer_94b5b/",
           full.name = T, 
           pattern = ".pdb")
```

``` r
library(bio3d)

pdbs <- pdbaln(pdb_files, fit = TRUE, exefile="msa")
```

    Reading PDB files:
    HIV_monomer_94b5b//HIV_monomer_94b5b_unrelaxed_rank_001_alphafold2_ptm_model_4_seed_000.pdb
    HIV_monomer_94b5b//HIV_monomer_94b5b_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb
    HIV_monomer_94b5b//HIV_monomer_94b5b_unrelaxed_rank_003_alphafold2_ptm_model_3_seed_000.pdb
    HIV_monomer_94b5b//HIV_monomer_94b5b_unrelaxed_rank_004_alphafold2_ptm_model_1_seed_000.pdb
    HIV_monomer_94b5b//HIV_monomer_94b5b_unrelaxed_rank_005_alphafold2_ptm_model_2_seed_000.pdb
    .....

    Extracting sequences

    pdb/seq: 1   name: HIV_monomer_94b5b//HIV_monomer_94b5b_unrelaxed_rank_001_alphafold2_ptm_model_4_seed_000.pdb 
    pdb/seq: 2   name: HIV_monomer_94b5b//HIV_monomer_94b5b_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb 
    pdb/seq: 3   name: HIV_monomer_94b5b//HIV_monomer_94b5b_unrelaxed_rank_003_alphafold2_ptm_model_3_seed_000.pdb 
    pdb/seq: 4   name: HIV_monomer_94b5b//HIV_monomer_94b5b_unrelaxed_rank_004_alphafold2_ptm_model_1_seed_000.pdb 
    pdb/seq: 5   name: HIV_monomer_94b5b//HIV_monomer_94b5b_unrelaxed_rank_005_alphafold2_ptm_model_2_seed_000.pdb 

``` r
pdbs
```

                                   1        .         .         .         .         50 
    [Truncated_Name:1]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:2]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:3]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:4]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:5]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
                                   ************************************************** 
                                   1        .         .         .         .         50 

                                  51        .         .         .         .        99 
    [Truncated_Name:1]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:2]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:3]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:4]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:5]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
                                   ************************************************* 
                                  51        .         .         .         .        99 

    Call:
      pdbaln(files = pdb_files, fit = TRUE, exefile = "msa")

    Class:
      pdbs, fasta

    Alignment dimensions:
      5 sequence rows; 99 position columns (99 non-gap, 0 gap) 

    + attr: xyz, resno, b, chain, id, ali, resid, sse, call

### RMSD

``` r
rd <- rmsd(pdbs, fit=T)
```

    Warning in rmsd(pdbs, fit = T): No indices provided, using the 99 non NA positions

``` r
range(rd)
```

    [1] 0.000 1.238

Add a heatmap display

``` r
library(pheatmap)

colnames(rd) <- paste0("m",1:5)
rownames(rd) <- paste0("m",1:5)
pheatmap(rd)
```

![](lab11_files/figure-commonmark/unnamed-chunk-4-1.png)

### RMSF

How far apart each amino acid is across all 5 Alphafold models

``` r
core <- core.find(pdbs)
```

     core size 98 of 99  vol = 2.325 
     core size 97 of 99  vol = 2.018 
     core size 96 of 99  vol = 1.778 
     core size 95 of 99  vol = 1.539 
     core size 94 of 99  vol = 1.247 
     core size 93 of 99  vol = 1 
     core size 92 of 99  vol = 0.759 
     core size 91 of 99  vol = 0.499 
     FINISHED: Min vol ( 0.5 ) reached

``` r
core.inds <- print(core, vol=0.5)
```

    # 92 positions (cumulative volume <= 0.5 Angstrom^3) 
      start end length
    1     3   3      1
    2     6  96     91

``` r
xyz <- pdbfit(pdbs, core.inds, outpath="corefit_structures")
```

``` r
rf <- rmsf(pdbs$xyz)
plot.bio3d(rf)
```

![](lab11_files/figure-commonmark/unnamed-chunk-6-1.png)

### Residue Conservation

``` r
aln_file <- list.files(path="HIV_monomer_94b5b/",
                       pattern=".a3m$",
                        full.names = TRUE)
```

``` r
aln <- read.fasta(aln_file[1], to.upper = TRUE)
```

    [1] " ** Duplicated sequence id's: 101 **"

we can score residue conservation in he alignment with the `conserv()`
function

``` r
sim <- conserv(aln)
```

``` r
plotb3(sim, typ="h")
```

![](lab11_files/figure-commonmark/unnamed-chunk-10-1.png)

``` r
con <- consensus(aln, cutoff =0.9)
con$seq
```

      [1] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [19] "-" "-" "-" "-" "-" "-" "D" "T" "G" "A" "-" "-" "-" "-" "-" "-" "-" "-"
     [37] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [55] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [73] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [91] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [109] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [127] "-" "-" "-" "-" "-" "-"

``` r
m1.pdb <- read.pdb(pdb_files[1])
occ <- vec2resno(sim[1:99], m1.pdb$atom$resno)
write.pdb(m1.pdb, o=occ, file="m1_conserv.pdb")
```

### pLDDT & PAE score plots

``` r
plotb3(pdbs$b[1,], typ="l", lwd=2)
points(pdbs$b[2,], typ="l", col="red")
points(pdbs$b[3,], typ="l", col="blue")
points(pdbs$b[4,], typ="l", col="darkgreen")
points(pdbs$b[5,], typ="l", col="orange")
abline(v=100, col="gray")
```

![](lab11_files/figure-commonmark/unnamed-chunk-13-1.png)

## 2. HIV-PR Dimer

### Read the AF models

``` r
pdb_files2 <- list.files(path="HIV_dimer_6bc3a_0",
           full.name = T, 
           pattern = ".pdb")
```

``` r
library(bio3d)

pdbs2 <- pdbaln(pdb_files2, fit = TRUE, exefile="msa")
```

    Reading PDB files:
    HIV_dimer_6bc3a_0/HIV_dimer_6bc3a_0_unrelaxed_rank_001_alphafold2_multimer_v3_model_2_seed_000.pdb
    HIV_dimer_6bc3a_0/HIV_dimer_6bc3a_0_unrelaxed_rank_002_alphafold2_multimer_v3_model_3_seed_000.pdb
    HIV_dimer_6bc3a_0/HIV_dimer_6bc3a_0_unrelaxed_rank_003_alphafold2_multimer_v3_model_5_seed_000.pdb
    HIV_dimer_6bc3a_0/HIV_dimer_6bc3a_0_unrelaxed_rank_004_alphafold2_multimer_v3_model_1_seed_000.pdb
    HIV_dimer_6bc3a_0/HIV_dimer_6bc3a_0_unrelaxed_rank_005_alphafold2_multimer_v3_model_4_seed_000.pdb
    .....

    Extracting sequences

    pdb/seq: 1   name: HIV_dimer_6bc3a_0/HIV_dimer_6bc3a_0_unrelaxed_rank_001_alphafold2_multimer_v3_model_2_seed_000.pdb 
    pdb/seq: 2   name: HIV_dimer_6bc3a_0/HIV_dimer_6bc3a_0_unrelaxed_rank_002_alphafold2_multimer_v3_model_3_seed_000.pdb 
    pdb/seq: 3   name: HIV_dimer_6bc3a_0/HIV_dimer_6bc3a_0_unrelaxed_rank_003_alphafold2_multimer_v3_model_5_seed_000.pdb 
    pdb/seq: 4   name: HIV_dimer_6bc3a_0/HIV_dimer_6bc3a_0_unrelaxed_rank_004_alphafold2_multimer_v3_model_1_seed_000.pdb 
    pdb/seq: 5   name: HIV_dimer_6bc3a_0/HIV_dimer_6bc3a_0_unrelaxed_rank_005_alphafold2_multimer_v3_model_4_seed_000.pdb 

``` r
pdbs2
```

                                   1        .         .         .         .         50 
    [Truncated_Name:1]HIV_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:2]HIV_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:3]HIV_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:4]HIV_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:5]HIV_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
                                   ************************************************** 
                                   1        .         .         .         .         50 

                                  51        .         .         .         .         100 
    [Truncated_Name:1]HIV_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:2]HIV_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:3]HIV_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:4]HIV_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:5]HIV_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
                                   ************************************************** 
                                  51        .         .         .         .         100 

                                 101        .         .         .         .         150 
    [Truncated_Name:1]HIV_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:2]HIV_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:3]HIV_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:4]HIV_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:5]HIV_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
                                   ************************************************** 
                                 101        .         .         .         .         150 

                                 151        .         .         .         .         200 
    [Truncated_Name:1]HIV_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFPQ
    [Truncated_Name:2]HIV_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFPQ
    [Truncated_Name:3]HIV_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFPQ
    [Truncated_Name:4]HIV_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFPQ
    [Truncated_Name:5]HIV_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFPQ
                                   ************************************************** 
                                 151        .         .         .         .         200 

                                 201        .         .         .         .         250 
    [Truncated_Name:1]HIV_dimer_   ITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGG
    [Truncated_Name:2]HIV_dimer_   ITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGG
    [Truncated_Name:3]HIV_dimer_   ITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGG
    [Truncated_Name:4]HIV_dimer_   ITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGG
    [Truncated_Name:5]HIV_dimer_   ITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGG
                                   ************************************************** 
                                 201        .         .         .         .         250 

                                 251        .         .         .         .         300 
    [Truncated_Name:1]HIV_dimer_   FIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFPQI
    [Truncated_Name:2]HIV_dimer_   FIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFPQI
    [Truncated_Name:3]HIV_dimer_   FIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFPQI
    [Truncated_Name:4]HIV_dimer_   FIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFPQI
    [Truncated_Name:5]HIV_dimer_   FIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFPQI
                                   ************************************************** 
                                 251        .         .         .         .         300 

                                 301        .         .         .         .         350 
    [Truncated_Name:1]HIV_dimer_   TLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGGF
    [Truncated_Name:2]HIV_dimer_   TLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGGF
    [Truncated_Name:3]HIV_dimer_   TLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGGF
    [Truncated_Name:4]HIV_dimer_   TLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGGF
    [Truncated_Name:5]HIV_dimer_   TLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIGGF
                                   ************************************************** 
                                 301        .         .         .         .         350 

                                 351        .         .         .         .     396 
    [Truncated_Name:1]HIV_dimer_   IKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:2]HIV_dimer_   IKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:3]HIV_dimer_   IKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:4]HIV_dimer_   IKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:5]HIV_dimer_   IKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
                                   ********************************************** 
                                 351        .         .         .         .     396 

    Call:
      pdbaln(files = pdb_files2, fit = TRUE, exefile = "msa")

    Class:
      pdbs, fasta

    Alignment dimensions:
      5 sequence rows; 396 position columns (396 non-gap, 0 gap) 

    + attr: xyz, resno, b, chain, id, ali, resid, sse, call

### RMSD

``` r
rd2 <- rmsd(pdbs2, fit=T)
```

    Warning in rmsd(pdbs2, fit = T): No indices provided, using the 396 non NA positions

``` r
range(rd2)
```

    [1]  0.000 19.224

``` r
library(pheatmap)

colnames(rd2) <- paste0("m",1:5)
rownames(rd2) <- paste0("m",1:5)
pheatmap(rd2)
```

![](lab11_files/figure-commonmark/unnamed-chunk-17-1.png)

### RMSF

``` r
rf2 <- rmsf(pdbs2$xyz)
plot.bio3d(rf2)
```

![](lab11_files/figure-commonmark/unnamed-chunk-18-1.png)

### Residue Conservation

``` r
aln_file2 <- list.files(path="HIV_dimer_6bc3a_0",
                       pattern=".a3m$",
                        full.names = TRUE)
```

``` r
aln2 <- read.fasta(aln_file2[1], to.upper = TRUE)
```

    [1] " ** Duplicated sequence id's: 101 **"
    [2] " ** Duplicated sequence id's: 101 **"

we can score residue conservation in he alignment with the `conserv()`
function

``` r
sim2 <- conserv(aln2)
```

``` r
plotb3(sim2, typ="h")
```

![](lab11_files/figure-commonmark/unnamed-chunk-22-1.png)

``` r
con2 <- consensus(aln2, cutoff =0.9)
con2$seq
```

      [1] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [19] "-" "-" "-" "-" "-" "-" "D" "T" "G" "A" "-" "-" "-" "-" "-" "-" "-" "-"
     [37] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [55] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [73] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [91] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [109] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [127] "-" "-" "-" "-" "-" "-"

``` r
m1.pdb2 <- read.pdb(pdb_files2[1])
occ2 <- vec2resno(sim2[1:396], m1.pdb2$atom$resno)
write.pdb(m1.pdb2, o=occ2, file="m1_conserv.pdb2")
```

### pLDDT & PAE score plots

``` r
plotb3(pdbs2$b[1,], typ="l", lwd=2)
points(pdbs2$b[2,], typ="l", col="red")
points(pdbs2$b[3,], typ="l", col="blue")
points(pdbs2$b[4,], typ="l", col="darkgreen")
points(pdbs2$b[5,], typ="l", col="orange")
abline(v=100, col="gray")
```

![](lab11_files/figure-commonmark/unnamed-chunk-25-1.png)

## 3. Find a gene protein

### Read the AF models

``` r
pdb_files3 <- list.files(path="find_a_gene_a8307",
           full.name = T, 
           pattern = ".pdb")
```

``` r
library(bio3d)

pdbs3 <- pdbaln(pdb_files3, fit = TRUE, exefile="msa")
```

    Reading PDB files:
    find_a_gene_a8307/find_a_gene_a8307_unrelaxed_rank_001_alphafold2_ptm_model_5_seed_000.pdb
    find_a_gene_a8307/find_a_gene_a8307_unrelaxed_rank_002_alphafold2_ptm_model_4_seed_000.pdb
    find_a_gene_a8307/find_a_gene_a8307_unrelaxed_rank_003_alphafold2_ptm_model_1_seed_000.pdb
    find_a_gene_a8307/find_a_gene_a8307_unrelaxed_rank_004_alphafold2_ptm_model_3_seed_000.pdb
    find_a_gene_a8307/find_a_gene_a8307_unrelaxed_rank_005_alphafold2_ptm_model_2_seed_000.pdb
    .....

    Extracting sequences

    pdb/seq: 1   name: find_a_gene_a8307/find_a_gene_a8307_unrelaxed_rank_001_alphafold2_ptm_model_5_seed_000.pdb 
    pdb/seq: 2   name: find_a_gene_a8307/find_a_gene_a8307_unrelaxed_rank_002_alphafold2_ptm_model_4_seed_000.pdb 
    pdb/seq: 3   name: find_a_gene_a8307/find_a_gene_a8307_unrelaxed_rank_003_alphafold2_ptm_model_1_seed_000.pdb 
    pdb/seq: 4   name: find_a_gene_a8307/find_a_gene_a8307_unrelaxed_rank_004_alphafold2_ptm_model_3_seed_000.pdb 
    pdb/seq: 5   name: find_a_gene_a8307/find_a_gene_a8307_unrelaxed_rank_005_alphafold2_ptm_model_2_seed_000.pdb 

``` r
pdbs3
```

                                   1        .         .         .         .         50 
    [Truncated_Name:1]find_a_gen   WVVCADMAAQYSVPDPTTPAKMFMNYQGLASYLSSGGQKTIILPYLYPLP
    [Truncated_Name:2]find_a_gen   WVVCADMAAQYSVPDPTTPAKMFMNYQGLASYLSSGGQKTIILPYLYPLP
    [Truncated_Name:3]find_a_gen   WVVCADMAAQYSVPDPTTPAKMFMNYQGLASYLSSGGQKTIILPYLYPLP
    [Truncated_Name:4]find_a_gen   WVVCADMAAQYSVPDPTTPAKMFMNYQGLASYLSSGGQKTIILPYLYPLP
    [Truncated_Name:5]find_a_gen   WVVCADMAAQYSVPDPTTPAKMFMNYQGLASYLSSGGQKTIILPYLYPLP
                                   ************************************************** 
                                   1        .         .         .         .         50 

                                  51        .         .         .         .         100 
    [Truncated_Name:1]find_a_gen   TFYNANRLTVCTIVFFYKGDNYWVIDTDYDNYAITYACRTLKDDGSCDDG
    [Truncated_Name:2]find_a_gen   TFYNANRLTVCTIVFFYKGDNYWVIDTDYDNYAITYACRTLKDDGSCDDG
    [Truncated_Name:3]find_a_gen   TFYNANRLTVCTIVFFYKGDNYWVIDTDYDNYAITYACRTLKDDGSCDDG
    [Truncated_Name:4]find_a_gen   TFYNANRLTVCTIVFFYKGDNYWVIDTDYDNYAITYACRTLKDDGSCDDG
    [Truncated_Name:5]find_a_gen   TFYNANRLTVCTIVFFYKGDNYWVIDTDYDNYAITYACRTLKDDGSCDDG
                                   ************************************************** 
                                  51        .         .         .         .         100 

                                 101        .         .         .         140 
    [Truncated_Name:1]find_a_gen   YSLVFSRNPRGLPPAIQRLVRQKQDEICMAGQFQPVLQSG
    [Truncated_Name:2]find_a_gen   YSLVFSRNPRGLPPAIQRLVRQKQDEICMAGQFQPVLQSG
    [Truncated_Name:3]find_a_gen   YSLVFSRNPRGLPPAIQRLVRQKQDEICMAGQFQPVLQSG
    [Truncated_Name:4]find_a_gen   YSLVFSRNPRGLPPAIQRLVRQKQDEICMAGQFQPVLQSG
    [Truncated_Name:5]find_a_gen   YSLVFSRNPRGLPPAIQRLVRQKQDEICMAGQFQPVLQSG
                                   **************************************** 
                                 101        .         .         .         140 

    Call:
      pdbaln(files = pdb_files3, fit = TRUE, exefile = "msa")

    Class:
      pdbs, fasta

    Alignment dimensions:
      5 sequence rows; 140 position columns (140 non-gap, 0 gap) 

    + attr: xyz, resno, b, chain, id, ali, resid, sse, call

### RMSD

``` r
rd3 <- rmsd(pdbs3, fit=T)
```

    Warning in rmsd(pdbs3, fit = T): No indices provided, using the 140 non NA positions

``` r
range(rd3)
```

    [1] 0.000 8.997

Add a heatmap display

``` r
library(pheatmap)

colnames(rd3) <- paste0("m",1:5)
rownames(rd3) <- paste0("m",1:5)
pheatmap(rd3)
```

![](lab11_files/figure-commonmark/unnamed-chunk-29-1.png)

### RMSF

``` r
rf3 <- rmsf(pdbs3$xyz)
plot.bio3d(rf3)
```

![](lab11_files/figure-commonmark/unnamed-chunk-30-1.png)

### Residue Conservation

``` r
aln_file3 <- list.files(path="find_a_gene_a8307",
                       pattern=".a3m$",
                        full.names = TRUE)
```

``` r
aln3 <- read.fasta(aln_file3[1], to.upper = TRUE)
```

    [1] " ** Duplicated sequence id's: 101 **"

we can score residue conservation in he alignment with the `conserv()`
function

``` r
sim3 <- conserv(aln3)
```

``` r
plotb3(sim3, typ="h")
```

![](lab11_files/figure-commonmark/unnamed-chunk-34-1.png)

``` r
con3 <- consensus(aln3, cutoff =0.9)
con3$seq
```

      [1] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [19] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [37] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [55] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [73] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [91] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [109] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [127] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [145] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [163] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [181] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"

``` r
m1.pdb3 <- read.pdb(pdb_files3[1])
occ3 <- vec2resno(sim2[1:140], m1.pdb3$atom$resno)
write.pdb(m1.pdb3, o=occ3, file="m1_conserv.pdb3")
```

### pLDDT & PAE score plots

``` r
plotb3(pdbs3$b[1,], typ="l", lwd=2)
points(pdbs3$b[2,], typ="l", col="red")
points(pdbs3$b[3,], typ="l", col="blue")
points(pdbs3$b[4,], typ="l", col="darkgreen")
points(pdbs3$b[5,], typ="l", col="orange")
abline(v=100, col="gray")
```

![](lab11_files/figure-commonmark/unnamed-chunk-37-1.png)
