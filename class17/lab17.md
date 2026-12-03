# Lab 17: Population Analysis
Julia Chon (200096129)

> Q13: Read this file into R and determine the sample size for each
> genotype and their corresponding median expression levels for each of
> these genotypes.
> `https://bioboot.github.io/bggn213_W19/classmaterial/rs8067378_ENSG00000172057.6.txt`

``` r
data <- read.table("https://bioboot.github.io/bggn213_W19/class-material/rs8067378_ENSG00000172057.6.txt",
                   header = TRUE)

head(data)
```

       sample geno      exp
    1 HG00367  A/G 28.96038
    2 NA20768  A/G 20.24449
    3 HG00361  A/A 31.32628
    4 HG00135  A/A 34.11169
    5 NA18870  G/G 18.25141
    6 NA11993  A/A 32.89721

Sample size for each genotype.

``` r
#sample size
table(data$geno)
```

    A/A A/G G/G 
    108 233 121 

Corresponding median expression levels for each genotype.

``` r
#median expression levels
tapply(data$exp, data$geno, median)
```

         A/A      A/G      G/G 
    31.24847 25.06486 20.07363 

> Q14: Generate a boxplot with a box per genotype, what could you infer
> from the relative expression value between A/A and G/G displayed in
> this plot? Does the SNP effect the expression of ORMDL3?

``` r
library (ggplot2)

ggplot(data, aes(geno,exp,fill=geno)) +
  geom_boxplot(notch=TRUE) +
  labs(title = "Boxplot of Expression Levels by Genotype",
       x = "Genotype",
       y = "Expression Level") +
  theme_minimal()
```

![](lab17_files/figure-commonmark/unnamed-chunk-4-1.png)

The A/A genotype has a higher median expression level compared to the
G/G genotype, as indicated by the boxplot, while the A/G genotype shows
an intermediate median expression level. This suggests that the SNP may
have an effect on the expression of ORMDL3, with the A/A genotype
potentially leading to increased expression levels and the G/G genotype
associated with lower expression levels. Further statistical analysis
would be needed to confirm the significance of this observation.
