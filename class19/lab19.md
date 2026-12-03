# Class 19: Pertussis and the CMI-PB project
Julia Chon (200096129)

- [Investigating pertussis cases by
  year](#investigating-pertussis-cases-by-year)
- [A tale of two vaccines (wP & aP)](#a-tale-of-two-vaccines-wp--ap)
- [Exploring CMI-PB data](#exploring-cmi-pb-data)
  - [Side note](#side-note)
  - [Joining multiple tables](#joining-multiple-tables)
- [Examine IgG Ab titer levels](#examine-igg-ab-titer-levels)
- [Obtaining CMI-PB RNASeq data](#obtaining-cmi-pb-rnaseq-data)

# Investigating pertussis cases by year

> Q1. Using either the archival file `(pertussis.csv)` or the most
> recent data on the NNDSS assign the CDC pertussis case number data to
> a data frame called cdc and use ggplot to make a plot of cases numbers
> over time.

``` r
cdc <- read.csv("pertussis.csv")
head(cdc)
```

      Year   Cases    Status
    1 1922 107,473 Finalized
    2 1923 164,191 Finalized
    3 1924 165,418 Finalized
    4 1925 152,003 Finalized
    5 1926 202,210 Finalized
    6 1927 181,411 Finalized

``` r
library(ggplot2)

cdc$Cases <- as.numeric(gsub(",", "", cdc$Cases))

ggplot(cdc) +
  aes(x = Year, y = Cases) +
  geom_point() +
  geom_line() +
  labs(title = "Pertussis Cases Over Time",
       x = "Year",
       y = "Number of Cases") +
  scale_y_continuous(labels = scales::comma)
```

![](lab19_files/figure-commonmark/unnamed-chunk-2-1.png)

# A tale of two vaccines (wP & aP)

> Q2. Using the ggplot geom_vline() function add lines to your previous
> plot for the 1948 introduction of the wP vaccine (DTP) and the 1992
> switch to aP vaccine (DTaP), along with the roll-out of “booster
> shots” in 2005 (Tdap). See example in the hint below. What do you
> notice?

``` r
ggplot(cdc) +
  aes(Year, Cases) +
  geom_point() +
  geom_line() +
  geom_vline(xintercept = 1948, color = "red") +
  geom_vline(xintercept = 1992, color = "blue") +
  geom_vline(xintercept = 2005, color = "green") +
  labs(title = "Pertussis Cases by Year (1922-2025)",
       x = "Year",
       y = "Number of cases") +
  scale_y_continuous(labels = scales::comma)
```

![](lab19_files/figure-commonmark/unnamed-chunk-3-1.png)

Pertussis cases dropped dramatically after the introduction of the wP
vaccine in 1948, reaching a low point in the 1970s. However, after the
switch to the aP vaccine in 1992, there was a noticeable increase in
pertussis cases, which continued to rise even after the introduction of
booster shots in 2005.

> Q3. Describe what happened after the introduction of the aP vaccine?
> Do you have a possible explanation for the observed trend?

After the introduction of the aP vaccine in 1992, there was a
significant increase in pertussis cases. One possible explanation for
this trend is that the aP vaccine, while safer and associated with fewer
side effects than the wP vaccine, may not provide as long-lasting
immunity. This could lead to waning immunity over time, resulting in
increased susceptibility to pertussis among vaccinated individuals.
Additionally, changes in diagnostic practices and increased awareness of
pertussis may have contributed to the observed rise in reported cases.

# Exploring CMI-PB data

``` r
# Allows us to read, write and process JSON data
library(jsonlite)
subject <- read_json("https://www.cmi-pb.org/api/subject", simplifyVector = TRUE) 
head(subject, 3)
```

      subject_id infancy_vac biological_sex              ethnicity  race
    1          1          wP         Female Not Hispanic or Latino White
    2          2          wP         Female Not Hispanic or Latino White
    3          3          wP         Female                Unknown White
      year_of_birth date_of_boost      dataset
    1    1986-01-01    2016-09-12 2020_dataset
    2    1968-01-01    2019-01-28 2020_dataset
    3    1983-01-01    2016-10-10 2020_dataset

> Q4. How many aP and wP infancy vaccinated subjects are in the dataset?

``` r
table(subject$infancy_vac)
```

    aP wP 
    87 85 

There are 87 aP and 85 wP infancy vaccinated subjects in the dataset.

> Q5. How many Male and Female subjects/patients are in the dataset?

``` r
table(subject$biological_sex)
```

    Female   Male 
       112     60 

There are 60 male and 112 female subjects/patients in the dataset.

> Q6. What is the breakdown of race and biological sex (e.g. number of
> Asian females, White males etc…)?

``` r
table(subject$race, subject$biological_sex)
```

                                               
                                                Female Male
      American Indian/Alaska Native                  0    1
      Asian                                         32   12
      Black or African American                      2    3
      More Than One Race                            15    4
      Native Hawaiian or Other Pacific Islander      1    1
      Unknown or Not Reported                       14    7
      White                                         48   32

## Side note

``` r
library(lubridate)
```

    Attaching package: 'lubridate'

    The following objects are masked from 'package:base':

        date, intersect, setdiff, union

``` r
today()
```

    [1] "2026-12-03"

``` r
#How many days have passed since new year 2000
today() - ymd("2000-01-01")
```

    Time difference of 9833 days

``` r
#What is this in years?
time_length( today() - ymd("2000-01-01"),  "years")
```

    [1] 26.92129

> Q7. Using this approach determine (i) the average age of wP
> individuals, (ii) the average age of aP individuals; and (iii) are
> they significantly different?

1)  Average age of wP individuals

``` r
subject$age <- time_length(today() - ymd(subject$year_of_birth), "years")
mean(subject$age[subject$infancy_vac == "wP"], na.rm = TRUE)
```

    [1] 37.56734

2)  Average age of aP individuals

``` r
mean(subject$age[subject$infancy_vac == "aP"], na.rm = TRUE)
```

    [1] 28.81663

3)  Are they significantly different?

``` r
t.test(subject$age[subject$infancy_vac == "wP"], 
       subject$age[subject$infancy_vac == "aP"])
```

        Welch Two Sample t-test

    data:  subject$age[subject$infancy_vac == "wP"] and subject$age[subject$infancy_vac == "aP"]
    t = 12.918, df = 104.03, p-value < 2.2e-16
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
      7.407351 10.094058
    sample estimates:
    mean of x mean of y 
     37.56734  28.81663 

> Q8. Determine the age of all individuals at time of boost?

``` r
subject$age_at_boost <- time_length(
  ymd(subject$date_of_boost) - ymd(subject$year_of_birth), "years")

subject$age_at_boost
```

      [1] 30.69678 51.07461 33.77413 28.65982 25.65914 28.77481 35.84942 34.14921
      [9] 20.56400 34.56263 30.65845 34.56263 19.56194 23.61944 27.61944 29.56331
     [17] 36.69815 19.65777 22.73511 35.65777 33.65914 31.65777 25.73580 24.70089
     [25] 28.70089 33.73580 19.73443 34.73511 19.73443 28.73648 27.73443 19.81109
     [33] 26.77344 33.81246 25.77413 19.81109 18.85010 19.81109 31.81109 22.81177
     [41] 31.84942 19.84942 18.85010 18.85010 19.90691 18.85010 20.90897 19.04449
     [49] 20.04381 19.90691 19.90691 19.00616 19.00616 20.04381 20.04381 20.07940
     [57] 21.08145 20.07940 20.07940 20.07940 32.26557 25.90007 23.90144 25.90007
     [65] 28.91992 42.92129 47.07461 47.07461 29.07324 21.07324 21.07324 28.15058
     [73] 24.15058 24.15058 21.14990 21.14990 31.20876 26.20671 32.20808 27.20876
     [81] 26.20671 21.20739 20.26557 22.26420 19.32375 21.32238 19.32375 19.32375
     [89] 22.41752 20.41889 21.41821 19.47707 23.47707 20.47639 21.47570 19.47707
     [97] 35.90965 28.73648 22.68309 20.83231 18.83368 18.83368 27.68241 32.68172
    [105] 27.68241 25.68378 23.68241 26.73785 32.73648 24.73648 25.79603 25.79603
    [113] 25.79603 31.79466 19.83299 21.91102 27.90965 24.06297 23.90965 27.12115
    [121] 22.12183 23.12115 26.17933 22.17933 29.17728 29.23477 26.23682 28.29295
    [129] 31.29363 26.29432 24.35044 27.35113 25.40999 32.41068 27.56194 27.41136
    [137] 24.50650 22.56263 29.56057 21.69473 26.69678 31.90691 19.90691 23.90691
    [145] 20.90623 31.00616 23.00616 35.00616 32.00548 32.00548 31.04449 28.12047
    [153] 25.11978 26.11910 26.19302 22.19302 26.19302 23.19507 29.19370 27.32923
    [161] 30.32717 24.55852 30.55715 32.55852 30.55715 22.67488 26.67488 32.67625
    [169] 20.67625 31.75086 20.86516 36.06297

> Q9. With the help of a faceted boxplot or histogram (see below), do
> you think these two groups are significantly different?

``` r
ggplot(subject) +
  aes(time_length(age, "year"),
      fill=as.factor(infancy_vac)) +
  geom_histogram(show.legend=FALSE) +
  facet_wrap(vars(infancy_vac), nrow=2) +
  xlab("Age in years")
```

    `stat_bin()` using `bins = 30`. Pick better value `binwidth`.

![](lab19_files/figure-commonmark/unnamed-chunk-15-1.png)

``` r
t.test(subject$age_at_boost[subject$infancy_vac == "wP"],
       subject$age_at_boost[subject$infancy_vac == "aP"])
```

        Welch Two Sample t-test

    data:  subject$age_at_boost[subject$infancy_vac == "wP"] and subject$age_at_boost[subject$infancy_vac == "aP"]
    t = 13.31, df = 128.25, p-value < 2.2e-16
    alternative hypothesis: true difference in means is not equal to 0
    95 percent confidence interval:
     7.189432 9.700267
    sample estimates:
    mean of x mean of y 
     30.36257  21.91772 

These two groups are significantly different in terms of age at the time
of boost, as indicated by the results of the t-test. The p-value is less
than 0.05, suggesting that there is a statistically significant
difference between the ages of individuals who received the wP vaccine
and those who received the aP vaccine at the time of their booster shot.

## Joining multiple tables

``` r
# Complete the API URLs...
library(jsonlite)
library(dplyr)
```

    Attaching package: 'dplyr'

    The following objects are masked from 'package:stats':

        filter, lag

    The following objects are masked from 'package:base':

        intersect, setdiff, setequal, union

``` r
specimen <- read_json("https://www.cmi-pb.org/api/specimen",
                      simplifyVector = TRUE)

titer <- read_json("https://www.cmi-pb.org/api/plasma_ab_titer",
                   simplifyVector = TRUE)
```

> Q10. Complete the code to join specimen and subject tables to make a
> new merged data frame containing all specimen records along with their
> associated subject details:

``` r
meta <- inner_join(specimen, subject)
```

    Joining with `by = join_by(subject_id)`

``` r
dim(meta)
```

    [1] 1503   15

``` r
head(meta)
```

      specimen_id subject_id actual_day_relative_to_boost
    1           1          1                           -3
    2           2          1                            1
    3           3          1                            3
    4           4          1                            7
    5           5          1                           11
    6           6          1                           32
      planned_day_relative_to_boost specimen_type visit infancy_vac biological_sex
    1                             0         Blood     1          wP         Female
    2                             1         Blood     2          wP         Female
    3                             3         Blood     3          wP         Female
    4                             7         Blood     4          wP         Female
    5                            14         Blood     5          wP         Female
    6                            30         Blood     6          wP         Female
                   ethnicity  race year_of_birth date_of_boost      dataset
    1 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    2 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    3 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    4 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    5 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    6 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
           age age_at_boost
    1 40.91992     30.69678
    2 40.91992     30.69678
    3 40.91992     30.69678
    4 40.91992     30.69678
    5 40.91992     30.69678
    6 40.91992     30.69678

> Q11. Now using the same procedure join meta with titer data so we can
> further analyze this data in terms of time of visit aP/wP, male/female
> etc.

``` r
abdata <- inner_join(titer, meta)
```

    Joining with `by = join_by(specimen_id)`

``` r
dim(abdata)
```

    [1] 52576    22

> Q12. How many specimens (i.e. entries in abdata) do we have for each
> isotype?

``` r
table(abdata$isotype)
```

      IgE   IgG  IgG1  IgG2  IgG3  IgG4 
     6698  5389 10117 10124 10124 10124 

# Examine IgG Ab titer levels

``` r
igg <- abdata |> filter(isotype == "IgG")
head(igg)
```

      specimen_id isotype is_antigen_specific antigen        MFI MFI_normalised
    1           1     IgG                TRUE      PT   68.56614       3.736992
    2           1     IgG                TRUE     PRN  332.12718       2.602350
    3           1     IgG                TRUE     FHA 1887.12263      34.050956
    4          19     IgG                TRUE      PT   20.11607       1.096366
    5          19     IgG                TRUE     PRN  976.67419       7.652635
    6          19     IgG                TRUE     FHA   60.76626       1.096457
       unit lower_limit_of_detection subject_id actual_day_relative_to_boost
    1 IU/ML                 0.530000          1                           -3
    2 IU/ML                 6.205949          1                           -3
    3 IU/ML                 4.679535          1                           -3
    4 IU/ML                 0.530000          3                           -3
    5 IU/ML                 6.205949          3                           -3
    6 IU/ML                 4.679535          3                           -3
      planned_day_relative_to_boost specimen_type visit infancy_vac biological_sex
    1                             0         Blood     1          wP         Female
    2                             0         Blood     1          wP         Female
    3                             0         Blood     1          wP         Female
    4                             0         Blood     1          wP         Female
    5                             0         Blood     1          wP         Female
    6                             0         Blood     1          wP         Female
                   ethnicity  race year_of_birth date_of_boost      dataset
    1 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    2 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    3 Not Hispanic or Latino White    1986-01-01    2016-09-12 2020_dataset
    4                Unknown White    1983-01-01    2016-10-10 2020_dataset
    5                Unknown White    1983-01-01    2016-10-10 2020_dataset
    6                Unknown White    1983-01-01    2016-10-10 2020_dataset
           age age_at_boost
    1 40.91992     30.69678
    2 40.91992     30.69678
    3 40.91992     30.69678
    4 43.92060     33.77413
    5 43.92060     33.77413
    6 43.92060     33.77413

> Q13. Complete the following code to make a summary boxplot of Ab titer
> levels (MFI) for all antigens:

``` r
ggplot(igg) +
  aes(MFI_normalised, antigen) +
  geom_boxplot() +
  xlim(0, 75) +
  facet_wrap(vars(visit), nrow = 2)
```

    Warning: Removed 5 rows containing non-finite outside the scale range
    (`stat_boxplot()`).

![](lab19_files/figure-commonmark/unnamed-chunk-22-1.png)

> Q14. What antigens show differences in the level of IgG antibody
> titers recognizing them over time? Why these and not others?

The antigens that show differences in the level of IgG antibody titers
over time are likely those that are more immunogenic or those that are
included in the vaccines. For example, antigens such as pertussis toxin
(PT), filamentous hemagglutinin (FHA), and pertactin (PRN) may show
significant differences in IgG levels because they are key components of
the pertussis vaccines and elicit strong immune responses. Other
antigens that are not part of the vaccine formulation may not show
significant changes in IgG levels over time, as they may not be
recognized by the immune system to the same extent.

We can attempt to examine differences between wP and aP here by setting
color and/or facet values of the plot to include `infancy_vac` status
(see below). However these plots tend to be rather busy and thus hard to
interpret easily.

``` r
ggplot(igg) +
  aes(MFI_normalised, antigen, col=infancy_vac ) +
  geom_boxplot(show.legend = FALSE) + 
  facet_wrap(vars(visit), nrow=2) +
  xlim(0,75) +
  theme_bw()
```

    Warning: Removed 5 rows containing non-finite outside the scale range
    (`stat_boxplot()`).

![](lab19_files/figure-commonmark/unnamed-chunk-23-1.png)

``` r
igg |>
ggplot() +
  aes(MFI_normalised, antigen, col=infancy_vac ) +
  geom_boxplot(show.legend = FALSE) + 
  xlim(0,75) +
  facet_wrap(vars(infancy_vac, visit), nrow=2)
```

    Warning: Removed 5 rows containing non-finite outside the scale range
    (`stat_boxplot()`).

![](lab19_files/figure-commonmark/unnamed-chunk-24-1.png)

> Q15. Filter to pull out only two specific antigens for analysis and
> create a boxplot for each. You can chose any you like. Below I picked
> a “control” antigen (“OVA”, that is not in our vaccines) and a clear
> antigen of interest (“FIM2/3”, one of the key virulence factors
> produced by the bacterium B. pertussis).

``` r
igg |>
  filter(antigen %in% c("FIM2/3", "OVA")) |>
  filter(visit %in% c(1:8)) |>
  ggplot() +
    aes(x=MFI_normalised, 
        y=antigen,
        col=infancy_vac) +
  geom_boxplot(show.legend = FALSE) +
  facet_wrap(vars(visit), nrow=2) +
  theme_bw()
```

![](lab19_files/figure-commonmark/unnamed-chunk-25-1.png)

> Q16. What do you notice about these two antigens time courses? What
> other antigens follow this trend of FIM2/3 and why?

FIM2/3 antibody titers increase over time, appear to peak around visit
5, and then decline, while OVA titers remain relatively constant. This
trend is similar for both wP and aP subjects. PT, PRN, and FHA follow a
similar trend because they are also targeted by the booster vaccine.

> Q17. Do you see any clear difference in aP vs. wP responses?

The aP group tends to have higher FIM2/3 antibody titers than the wP
group, particularly at later visits. This suggests that infancy
vaccination type may influence the strength and duration of
antigen-specific immune responses.

Lets finish this section by looking at the 2021 dataset IgG PT antigen
levels time-course:

``` r
abdata |> 
  filter(dataset == "2021_dataset") |> 
  filter(isotype == "IgG") |>
  filter(antigen == "PT") |>
  ggplot() +
    aes(x=planned_day_relative_to_boost,
        y=MFI_normalised,
        col=infancy_vac,
        group=subject_id) +
    geom_point() +
    geom_line() +
    geom_vline(xintercept=0, linetype="dashed") +
    geom_vline(xintercept=14, linetype="dashed") +
  labs(title="2021 dataset IgG PT",
       subtitle = "Dashed lines indicate day 0 (pre-boost) and 14 (apparent peak levels)")
```

![](lab19_files/figure-commonmark/unnamed-chunk-26-1.png)

# Obtaining CMI-PB RNASeq data

``` r
url <- "https://www.cmi-pb.org/api/v2/rnaseq?versioned_ensembl_gene_id=eq.ENSG00000211896.7"

rna <- read_json(url, simplifyVector = TRUE) 
```

``` r
meta <- inner_join(specimen, subject)
```

    Joining with `by = join_by(subject_id)`

``` r
ssrna <- inner_join(rna, meta)
```

    Joining with `by = join_by(specimen_id)`

> Q18. Make a plot of the time course of gene expression for IGHG1 gene
> (i.e. a plot of `visit` vs. `tpm`).

``` r
ggplot(ssrna) +
  aes(visit, tpm, group=subject_id) +
  geom_point() +
  geom_line(alpha=0.2)
```

![](lab19_files/figure-commonmark/unnamed-chunk-29-1.png)

> Q19.: Change your last plot to use x axis of
> planned_day_relative_to_boost and filter to include only days less
> than 100. What do you notice about the expression of this gene
> (i.e. when is it at it’s maximum level)?

``` r
ggplot(ssrna |> filter(planned_day_relative_to_boost < 100)) +
  aes(planned_day_relative_to_boost, tpm, group=subject_id) +
  geom_point() +
  geom_line(alpha=0.2)
```

![](lab19_files/figure-commonmark/unnamed-chunk-30-1.png)

The expression of this gene generally peaks around day 7 after booster
vaccination and then declines. Some individuals show later peaks.

> Q20. Does this pattern in time match the trend of antibody titer data?
> If not, why not? What peaks first gene expression or antibody levels?

Both gene expression and antibody titers increase and then decline.
However, gene expression peaks first at visit 4, while antibody titers
peak around visit 5. This is because antibodies take time to accumulate
and are long-lived, allowing antibody levels to remain elevated even
after gene expression declines.
