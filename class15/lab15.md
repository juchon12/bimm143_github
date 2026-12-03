# Class 15: UNIX and AWS
Julia Chon (200096129)

Nano is a simple text editor. Some key UNIX commands include: - pwd:
print working directory (location) - cd: change directory (move files) -
ls: list files in current directory - mkdir: make a new directory (new
folder) - less: pager to display/read text files (q to exit) - rm:
remove, i.e. delete (BE CAREFUL)

> Q. Can you list out all PDF files in your Downloads?

ls ~/Downloads/\*.pdf

> Q. Can I create a new directory in my ~/Downloads dire called pdfs?

mkdir ~/Downloads/pdfs

> Q. Can I move all my PDF files to my new pdfs dir? (i.e. tidy up my
> PDF files)

Change the permission on our AWS keyfile: chmod 400
“~/Downloads/bimm143_f26.pem”

Save keyfile to a shell variable \$KEY:
KEY=“/Users/JuliaChon/Downloads/bimm143_f26.pem”

SERVER=ubuntu@ec2-54-149-133-100.us-west-2.compute.amazonaws.com

to connect: ssh -i \$KEY \$SERVER

scp -i \$KEY \$SERVER:/home/ubuntu/work/mm-second.x.zebrafish.tsv .

> Q1. What does the star character accomplish? It is a wild card that it
> allows you to select all of the files under .faa.gz.

> Q2. How many sequences are in this mouse.1.protein.faa file? 57055

> Q3. What happens if you run the above head command without the \>
> mm-first.fa part?

It will just print the first 11 lines of the mouse.1.protein.faa file
onto the screen instead of to a file.

> Q4. What happens if you were to use two ‘\>’ symbols (i.e. \>\>
> mm-first.fa)?

The `>>` symbol appends the output to the end of the file instead of
overwriting it.

> Q5. How would you determine how many sequences are in the mm-second.fa
> file?

grep -c “^\>” mm-second.fa

> Q6. From reading your results into R how many alignments did we
> generate statistics for in total?

``` r
res <- read.delim("mm-second.x.zebrafish.tsv", header=FALSE)

# Set the colnames
colnames(res) <- c("qseqid", "sseqid", "pident",
                   "length", "mismatch", "gapopen",
                   "qstart", "qend", "sstart",
                   "send", "evalue", "bitscore")
```

``` r
nrow(res)
```

    [1] 52447

> Q7. Using the ggplot2 package make a histogram of the bitscore values.
> What do you notice here? Recall that larger bitscores are better. What
> are the 6 number summary statistics of these bitscore values?

``` r
library(ggplot2)

ggplot(res) +
  aes(x = bitscore) +
  geom_histogram(bins = 30)
```

![](lab15_files/figure-commonmark/unnamed-chunk-3-1.png)

``` r
summary(res$bitscore)
```

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
       26.2   184.0   225.0   223.3   266.0   897.0 

The distribution is right skewed, with a long tail to the right. This
indicates that most alignments have relatively low bitscores, while a
few have exceptionally high bitscores, representing stronger alignments.
Most alignments have bitscores between approximately 150-300 with the
highest frequency occuring around a bitscore of 250.

> Q8. From a new plot determine if there is a straightforward
> relationship between percent identity (pident) and bitscore (bitscore)
> for the alignments we generated (i.e. a plot of pident vs bitscore)?

``` r
ggplot(res) +
  aes(x = pident, y = bitscore) +
  geom_point()
```

![](lab15_files/figure-commonmark/unnamed-chunk-5-1.png)

There is a general positive relationship between percent identity and
bitscore. As percent identity increases, bitscore tends to increase, but
the relationship is not perfectly linear. There are some outliers where
high percent identity does not correspond to high bitscore, indicating
that other factors may also influence the bitscore.

> Q9. Finally, generate the following plot with associated trend line?

``` r
ggplot(res) +
  aes(x = pident * length, y = bitscore) +
  geom_point(alpha = 0.2) +
  geom_smooth(method = "lm", se = FALSE, color = "red")
```

    `geom_smooth()` using formula = 'y ~ x'

![](lab15_files/figure-commonmark/unnamed-chunk-6-1.png)

The length column includes gaps introduced during sequence alignment,
while qend - qstart measures the difference between the query’s ending
and starting positions.

> Q10. Can you generate a similar plot with -log(evalue) on the y-axis?
> Why do we typically work with -log values in this case? Note that an
> E-value of exactly 0 gives Inf here, so those points will be dropped
> from your plot.

``` r
ggplot(res) + 
  aes(x = pident * length, y = -log10(evalue)) +
  geom_point(alpha = 0.2) +
  geom_smooth(method = "lm", se = FALSE, color = "red")
```

    `geom_smooth()` using formula = 'y ~ x'

    Warning: Removed 284 rows containing non-finite outside the scale range
    (`stat_smooth()`).

![](lab15_files/figure-commonmark/unnamed-chunk-7-1.png)

We typically use -log(E-value) because E-values can be extremely small
and span a wide range of magnitudes. Taking the negative logarithm makes
these values easier to visualize and compare. It also transforms smaller
E-values into larger positive values, allowing more statistically
significant alignments to appear higher on the graph.
