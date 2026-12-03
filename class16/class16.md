# Class 16: Analyzing sequencing data in the cloud
Julia Chon (200096129)

## Background

In this class, we will learn how to analyze sequencing data in the cloud
using AWS.

To start a new instance we will visit https://awsed.ucsd.edu/

chmod 400 “bimm143_jc.pem” ssh -i “bimm143_jc.pem”
ubuntu@ec2-184-34-108-45.us-west-2.compute.amazonaws.com

KEY=~/Downloads/bimm143_jc.pem
SERVER=ubuntu@ec2-184-34-108-45.us-west-2.compute.amazonaws.com

> Q2. Can we transfer a file from our new AWS computer back to my
> laptop?

In a new terminal, on my laptop, I will: First move `cd` to where my
keyfile is `cd~/Downloads`

Check the `cd` with `pwd`

Then run the `scp` connection command:
`scp -i $KEY $SERVER:remote_file local_file`
`scp -i "bimm143_jc.pem" ubuntu@ec2-184-34-108-45.us-west-2.compute.amazonaws.com:test.md .`

> Q3. Can I copy/transfer a local file to my remote AWS?

Go to where the file is `cd~/Downloads` Then check the file is there
with `ls` Now run `scp` to the remote machine

scp -i \$KEY local.md \$SERVER:.
`scp -i "bimm143_jc.pem" local.md ubuntu@ec2-184-34-108-45.us-west-2.compute.amazonaws.com:.`

> Q4. Can I transfer a local file to my remote AWS instance and name it
> `torture.md`?

`scp -i "bimm143_jc.pem" local.md ubuntu@ec2-184-34-108-45.us-west-2.compute.amazonaws.com:torture.md`

------------------------------------------------------------------------

## !! Remember to STOP your AWS instance !!

GO back to https://awsed.ucsd.edu/ Click Instance State \> STOP

------------------------------------------------------------------------

# Github CoPilot Play

``` r
# make a vector x with 1:5
x <- 1:5

#add 10 to x
x + 10
```

    [1] 11 12 13 14 15

Plot x

``` r
plot(x)
```

![](class16_files/figure-commonmark/unnamed-chunk-2-1.png)

q: what is the definition of variance? Variance is a measure of how much
the values in a dataset differ from the mean of that dataset. It
quantifies the spread or dispersion of the data points. A higher
variance indicates that the data points are more spread out from the
mean, while a lower variance indicates that they are closer to the mean.

> Q. Write a function called `gc_content()` with the help of CoPilot.

First make a test sequence where I know what the answer should be.

``` r
s1 <- "ATGC"
```

Now we can calculate the GC content of this sequence.

``` r
gc_content <- function(sequence) {
  # Convert the sequence to uppercase to ensure consistency
  sequence <- toupper(sequence)
  
  # Count the number of G and C nucleotides
  gc_count <- sum(strsplit(sequence, NULL)[[1]] %in% c("G", "C"))
  
  # Calculate the GC content as a percentage
  gc_percentage <- (gc_count / nchar(sequence)) * 100
  
  return(gc_percentage)
}
```

Test our function with the test sequence

``` r
gc_content(s1)
```

    [1] 50

Test on a longer sequence `s2` that is 30 characters long and has a
known GC content of 50%.

``` r
s2 <- "ATGCATGCATGCATGCATGCATGCATGC"
nchar(s2) # Check the length of the sequence
```

    [1] 28

``` r
gc_content(s2)
```

    [1] 50
