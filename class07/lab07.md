# Class 07: Machine Learning 1
Julia Chon (200096129)

- [Background](#background)
- [K-means](#k-means)
- [Hierarchial Clustering](#hierarchial-clustering)
- [Principal Component Analysis: PCA](#principal-component-analysis-pca)
  - [Analysis of UK food data](#analysis-of-uk-food-data)
  - [Data import](#data-import)
  - [Using ggplot and the need for “tidy”
    data](#using-ggplot-and-the-need-for-tidy-data)
  - [Pair plots and heatmaps](#pair-plots-and-heatmaps)
  - [Heatmaps](#heatmaps)
- [PCA to the rescue!](#pca-to-the-rescue)

## Background

Today we will explore some core machine learning methods that are very
popular in bioinformatics. These include **clustering** and
**dimensionality reduction**.

## K-means

The main function in “base R” for K-means clustering is called
`kmeans()`.

Before we go too deep, let’s make up some “simple” data that we can
cluster and know if we are getting good results or not. To do this, we
can use the `rnorm()` function:

``` r
rnorm(10)
```

     [1] -0.71074983  1.85115653 -0.64120347  1.52468930 -0.03292698 -0.64313718
     [7]  0.10254115  0.21515128  3.00833472 -0.51059741

``` r
hist(rnorm(1000))
```

![](lab07_files/figure-commonmark/unnamed-chunk-2-1.png)

Give me 30 points centered at -3 and a second set with a mean of +3.

``` r
tmp <- c(rnorm(30, mean = -3), rnorm(30, mean = +3))
 x <- cbind(tmp, rev(tmp))
 plot(x)
```

![](lab07_files/figure-commonmark/unnamed-chunk-3-1.png)

Now try `kmeans()` on this input data `x`

``` r
k <- kmeans(x, centers = 2)
k
```

    K-means clustering with 2 clusters of sizes 30, 30

    Cluster means:
            tmp          
    1 -3.122489  2.878882
    2  2.878882 -3.122489

    Clustering vector:
     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

    Within cluster sum of squares by cluster:
    [1] 49.77695 49.77695
     (between_SS / total_SS =  91.6 %)

    Available components:

    [1] "cluster"      "centers"      "totss"        "withinss"     "tot.withinss"
    [6] "betweenss"    "size"         "iter"         "ifault"      

To get to the results we can use `k$size` to access each component
results:

> Q. How many points are in each cluster?

``` r
k$size
```

    [1] 30 30

> Q. What “component” of your results object details cluster membership?

``` r
k$cluster
```

     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

> Q. What “component” of your results object details cluster centers?

``` r
k$centers
```

            tmp          
    1 -3.122489  2.878882
    2  2.878882 -3.122489

> Q. Make a results figure of our data with points colored by cluster
> along with cluster centers.

``` r
plot(x, col = c("red", "black"))
```

![](lab07_files/figure-commonmark/unnamed-chunk-8-1.png)

``` r
plot(x, col=k$cluster)
points(k$centers, col="blue", pch =15)
```

![](lab07_files/figure-commonmark/unnamed-chunk-9-1.png)

> Q. Run `kmeans` again and cluster into 4 clusters producing a results
> figure with points colored by cluster and showing the cluster centers.

``` r
k2 <- kmeans(x, centers = 4)
plot(x, col=k2$cluster)
points(k2$centers, col="blue", pch =15)
```

![](lab07_files/figure-commonmark/unnamed-chunk-10-1.png)

> **NB** You need to tell k-means the number of clusters (i.e. set
> `centers` = 2)!!

One approach is to try diifferent values for `centers` and then pick the
best one.

``` r
ans <- NULL

for(i in 1:10){
  #cat(i, "\n")
 km <- kmeans(x, centers=i) 
 ans <- c(ans, km$tot.withinss)
}
```

``` r
plot(ans, typ="o", 
  xlab="Number of Clusters",
  ylab="Total Sum of Squares Distance")
```

![](lab07_files/figure-commonmark/unnamed-chunk-12-1.png)

## Hierarchial Clustering

The main function in “base R” for **Hierarchial Clustering** is called
`hclust()`. This function does not take your “raw” data for clustering.
We must first build a “distance matrix” from your data and pass that as
an input for `hclust()`.

``` r
d <- dist(x)
hc <- hclust(d)
hc
```

    Call:
    hclust(d = d)

    Cluster method   : complete 
    Distance         : euclidean 
    Number of objects: 60 

``` r
plot(hc)
abline(h=8, col="red")
```

![](lab07_files/figure-commonmark/unnamed-chunk-14-1.png)

Once we have our `hclust()` object (our “tree”), we can “cut” the tree
to reveal the clustering pattern:

``` r
cutree(hc, h=8)
```

     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

You can use either `h` or `k` arguments to `cutree()`.

``` r
cutree(hc, k=4)
```

     [1] 1 1 2 1 2 1 2 2 1 1 1 1 1 1 1 1 1 1 1 1 2 1 1 1 1 2 1 1 1 1 3 3 3 3 4 3 3 3
    [39] 3 4 3 3 3 3 3 3 3 3 3 3 3 3 4 4 3 4 3 4 3 3

> Q. Make a plot of input data `x` with your clusters from `hclust()`
> (i.e. colored by cluster membership from cutting the tree).

``` r
grps <- cutree(hc, h=8)
plot(x, col=grps)
```

![](lab07_files/figure-commonmark/unnamed-chunk-17-1.png)

## Principal Component Analysis: PCA

PCA is a dimensionality reduction method that is popular for revealing
patterns in compex datasets.

### Analysis of UK food data

Let’s look at some data on eating habits of people from the UK to see if
there are patterns and trends that have some regions being distinct from
others.

### Data import

The data is made available in CSV format so we can use `read.csv()`:

``` r
#input file
url <- "https://tinyurl.com/UK-foods"
x <- read.csv(url)
```

> Q1. How many rows and columns are in your new data frame named x? What
> R functions could you use to answer this questions?

``` r
nrow(x)
```

    [1] 17

``` r
ncol(x)
```

    [1] 5

``` r
dim(x)
```

    [1] 17  5

``` r
#preview the first 6 rows
head(x)
```

                   X England Wales Scotland N.Ireland
    1         Cheese     105   103      103        66
    2  Carcass_meat      245   227      242       267
    3    Other_meat      685   803      750       586
    4           Fish     147   160      122        93
    5 Fats_and_oils      193   235      184       209
    6         Sugars     156   175      147       139

``` r
#set proper row names
rownames(x) <- x[,1]
x <- x[,-1]
head(x)
```

                   England Wales Scotland N.Ireland
    Cheese             105   103      103        66
    Carcass_meat       245   227      242       267
    Other_meat         685   803      750       586
    Fish               147   160      122        93
    Fats_and_oils      193   235      184       209
    Sugars             156   175      147       139

``` r
#check dimensions again
dim(x)
```

    [1] 17  4

``` r
#alternative way to set correct row names
x <- read.csv(url, row.names=1)
head(x)
```

                   England Wales Scotland N.Ireland
    Cheese             105   103      103        66
    Carcass_meat       245   227      242       267
    Other_meat         685   803      750       586
    Fish               147   160      122        93
    Fats_and_oils      193   235      184       209
    Sugars             156   175      147       139

> Q2. Which approach to solving the ‘row-names problem’ mentioned above
> do you prefer and why? Is one approach more robust than another under
> certain circumstances?

The second approach is preferable because it is simpler and uses less
lines of code. However, the first approach is more robust as you can
look at the data before deciding which column to use as row names.

Some plots:

``` r
#Using base R
barplot(as.matrix(x), beside=T, col=rainbow(nrow(x)))
```

![](lab07_files/figure-commonmark/unnamed-chunk-24-1.png)

> Q3. Changing what optional argument in the above barplot() function
> results in the following plot?

Changing the argument `beside` to equal F results in the following plot.

``` r
barplot(as.matrix(x), beside=F, col=rainbow(nrow(x)))
```

![](lab07_files/figure-commonmark/unnamed-chunk-25-1.png)

### Using ggplot and the need for “tidy” data

``` r
library(tidyr)

# Convert data to long format for ggplot with `pivot_longer()`
x_long <- x |> 
          tibble::rownames_to_column("Food") |> 
          pivot_longer(cols = -Food, 
                       names_to = "Country", 
                       values_to = "Consumption")

dim(x_long)
```

    [1] 68  3

``` r
head(x_long)
```

    # A tibble: 6 × 3
      Food            Country   Consumption
      <chr>           <chr>           <int>
    1 "Cheese"        England           105
    2 "Cheese"        Wales             103
    3 "Cheese"        Scotland          103
    4 "Cheese"        N.Ireland          66
    5 "Carcass_meat " England           245
    6 "Carcass_meat " Wales             227

Create a group bar plot

``` r
library(ggplot2)

ggplot(x_long) +
  aes(Country, Consumption, fill = Food) +
  geom_col(position = "dodge") +
  theme_bw()
```

![](lab07_files/figure-commonmark/unnamed-chunk-27-1.png)

> Q4: Changing what optional argument in the above ggplot() code results
> in a stacked barplot figure?

``` r
ggplot(x_long) +
  aes(Country, Consumption, fill = Food) +
  geom_col(position = "stack") +
  theme_bw()
```

![](lab07_files/figure-commonmark/unnamed-chunk-28-1.png)

### Pair plots and heatmaps

One plot that can be useful for relatively small datasets is a `pairs()`
plot.

> Q5: We can use the pairs() function to generate all pairwise plots for
> our countries. Can you make sense of the following code and resulting
> figure? What does it mean if a given point lies on the diagonal for a
> given plot?

The `pairs()` function creates scatterplots comparing the consumption of
different foods across countries. The `rainbow()` function assigns
different colors to each country, and `pch`=16 makes the points solid
circles. If a point lies on the diagonal line in a scatterplot, it means
that the country consumes equal amounts of the two foods being compared.

``` r
pairs(x, col=rainbow(nrow(x)), pch=16)
```

![](lab07_files/figure-commonmark/unnamed-chunk-29-1.png)

> **Key point**: Even relatively small datasets can prove challenging to
> interpret

Given that it is quite difficult to make sense of even this relatively
small data set. Hopefully, we can clearly see that a powerful analytical
method is absolutely necessary if we wish to observe trends and patterns
in larger datasets.

### Heatmaps

``` r
library(pheatmap)

pheatmap(as.matrix(x))
```

![](lab07_files/figure-commonmark/unnamed-chunk-30-1.png)

> Q6. Based on the pairs and heatmap figures, which countries cluster
> together and what does this suggest about their food consumption
> patterns? Can you easily tell what the main differences between N.
> Ireland and the other countries of the UK in terms of this data-set?

Based on the pairs and heatmap figures, England and Wales cluster
together, suggesting that they have food consumption patterns. We can
easily tell that compared to other countries of the U.K. within this
dataset, N. Ireland consumes more fresh potatoes and less fresh fruit.

## PCA to the rescue!

The main function in “base R” for PCA is called `prcomp()`: This
function will require the transpose of our dataset.

``` r
# Use the prcomp() PCA function 
pca <- prcomp(t(x))
```

We can see how well our PCA results are doing in terms of the *variance
captured* from the original data in each PC.

``` r
summary(pca)
```

    Importance of components:
                                PC1      PC2      PC3       PC4
    Standard deviation     324.1502 212.7478 73.87622 2.921e-14
    Proportion of Variance   0.6744   0.2905  0.03503 0.000e+00
    Cumulative Proportion    0.6744   0.9650  1.00000 1.000e+00

I can see what is in my `pca` result object by:

``` r
attributes(pca)
```

    $names
    [1] "sdev"     "rotation" "center"   "scale"    "x"       

    $class
    [1] "prcomp"

Of these `pca$x` is our main result. We can use it to make a results
figure often called a PCA plot (or score-plot).

``` r
pca$x
```

                     PC1         PC2        PC3           PC4
    England   -144.99315   -2.532999 105.768945 -9.152022e-15
    Wales     -240.52915 -224.646925 -56.475555  5.560040e-13
    Scotland   -91.86934  286.081786 -44.415495 -6.638419e-13
    N.Ireland  477.39164  -58.901862  -4.877895  1.329771e-13

> Q7. Complete the code below to generate a plot of PC1 vs PC2

``` r
library(ggplot2)

# Plot PC1 vs PC2 with ggplot
ggplot(pca$x) +
  aes(PC1, PC2) +
  geom_point()
```

![](lab07_files/figure-commonmark/unnamed-chunk-35-1.png)

> Q8. Customize your plot so that the colors of the country names match
> the colors in our UK and Ireland map and table at start of this
> document.

``` r
ggplot(pca$x) +
  aes(PC1, PC2) +
  geom_point(col=c("orange","red", "blue", "green"))
```

![](lab07_files/figure-commonmark/unnamed-chunk-36-1.png)

A “loadings” plot can show us how the original dimensions/variables
contribute to our new PC axis. This is detailed in the `pca$rotation`
component of our result object.

``` r
pca$rotation
```

                                 PC1          PC2         PC3          PC4
    Cheese              -0.056955380  0.016012850  0.02394295 -0.409382587
    Carcass_meat         0.047927628  0.013915823  0.06367111  0.729481922
    Other_meat          -0.258916658 -0.015331138 -0.55384854  0.331001134
    Fish                -0.084414983 -0.050754947  0.03906481  0.022375878
    Fats_and_oils       -0.005193623 -0.095388656 -0.12522257  0.034512161
    Sugars              -0.037620983 -0.043021699 -0.03605745  0.024943337
    Fresh_potatoes       0.401402060 -0.715017078 -0.20668248  0.021396007
    Fresh_Veg           -0.151849942 -0.144900268  0.21382237  0.001606882
    Other_Veg           -0.243593729 -0.225450923 -0.05332841  0.031153231
    Processed_potatoes  -0.026886233  0.042850761 -0.07364902 -0.017379680
    Processed_Veg       -0.036488269 -0.045451802  0.05289191  0.021250980
    Fresh_fruit         -0.632640898 -0.177740743  0.40012865  0.227657348
    Cereals             -0.047702858 -0.212599678 -0.35884921  0.100043319
    Beverages           -0.026187756 -0.030560542 -0.04135860 -0.018382072
    Soft_drinks          0.232244140  0.555124311 -0.16942648  0.222319484
    Alcoholic_drinks    -0.463968168  0.113536523 -0.49858320 -0.273126013
    Confectionery       -0.029650201  0.005949921 -0.05232164  0.001890737

``` r
ggplot(pca$rotation) +
  aes(PC1,rownames(pca$rotation)) +
  geom_col()
```

![](lab07_files/figure-commonmark/unnamed-chunk-38-1.png)

> Q9: Generate a similar ‘loadings plot’ for PC2. What two food groups
> feature prominantely and what does PC2 maninly tell us about?

Soft drinks and fresh potatoes are featured prominantly. PC2 mainly
tells us about the differences in consumption patterns between
countries, particularly between those that consume more fresh potatoes
and those that consume more soft drinks.

``` r
ggplot(pca$rotation) +
  aes(PC2,rownames(pca$rotation)) +
  geom_col()
```

![](lab07_files/figure-commonmark/unnamed-chunk-39-1.png)
