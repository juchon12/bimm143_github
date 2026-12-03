# Class 6: R Functions
Julia Chon (200096129)

- [Background](#background)
- [Q1. Write your first R function:
  `add()`](#q1-write-your-first-r-function-add)
- [Q2. Write a `generate_dna()`
  function](#q2-write-a-generate_dna-function)
- [Q3. Write a `generate_protein()`
  function](#q3-write-a-generate_protein-function)
- [Q4. Generate random protein sequences of length 6 to
  13](#q4-generate-random-protein-sequences-of-length-6-to-13)
- [Q5. BLASTp search against nr — are your peptides “unique in
  nature”?](#q5-blastp-search-against-nr--are-your-peptides-unique-in-nature)
- [Q6. Connecting your findings to immunology (MHC class II and T-cell
  activation)](#q6-connecting-your-findings-to-immunology-mhc-class-ii-and-t-cell-activation)

## Background

All functions in R have at least 3 things: - a *name* (we pick a name
and use it to call the function) -input *argument* (one or more comma
separated inputs that go inside the bracket when we call the function)
-the *body* (the lines of R code that do the work of the function)

## Q1. Write your first R function: `add()`

**a.** Write a first simple function add() to add numbers together.

``` r
#use the simple function add() to add 5 + 10
add <- function(x,y) {
  #add the two input numbers together
  result <- x + y
  
  #return the sum of the two inputs
  return(result)
}

#test the function
add(4,7)
```

    [1] 11

**b.** Adapt your first function so it can take a single input vector or
two inputs as before

``` r
# adapt your first function so it can take a single input vector or two inputs as before
add <- function(x, y=0) {
  # if y is not given, y default is 0 and only the x value will return
  result <- x + y
  
  return(result)
}

#test
add(4,7)
```

    [1] 11

``` r
#test using a vector
add <- function (x, y=0){
  sum(x+y)
}
 
#test
add(c(4, 7, 10))
```

    [1] 21

**c.** Create a third version of your function that can add any number
of inputs that the user provides

``` r
#The ... allows the you to enter any number of inputs
add <- function(...) {
  result <- sum(c(...))
  return(result)
}

#test
add(1, 2, 3, -4)
```

    [1] 2

## Q2. Write a `generate_dna()` function

Write a function generate_dna() that returns a random DNA sequence of a
length specified by the user.

**a.** Your first version should return a multi-element vector of single
character nucleotides. For example generate_dna(6) might return “A”,
“T”, “T”, “G”, “A”, “C”.

*Use base R functions that you may find useful such as `sample`*.

There are two **required arguments** (inputs I must give that don’t have
a default value).

``` r
#create a sample function
sample(x = 1:10, size = 1)
```

    [1] 6

We can use this with “A”, “T”, “G”, “C” as input x to make a random
nucleotide sequence.

``` r
#create a sample function using nucleotides
sample(c("A", "T", "G", "C"), size = 2)
```

    [1] "C" "G"

``` r
#add an argument to create a larger size
sample(c("A", "T", "G", "C"), size = 6, replace = TRUE)
```

    [1] "T" "A" "G" "A" "G" "T"

We now have a working snipet of code that does something useful. This
can serve as the “body” of our first `generate_dna` function.

``` r
generate_dna <- function(len){
  sample(x=c("A", "T", "G", "C"), size = len, replace = TRUE)
}

#returns a multi-element vector of single character nucleotides
generate_dna(6)
```

    [1] "C" "A" "A" "T" "A" "C"

**b.** Your second version should optionally be able to return either a
multi-element vector of single character nucleotides (as before) or a
single character string (not a vector of single letters but a singe
vector of multiple letters).

The `paste()` and `if` functions will be useful here

``` r
#practice "if" function
flag <- TRUE
 if(flag) {
   cat("Look at me!")
 } else {
  cat ("Nooo!")
}
```

    Look at me!

``` r
#randomly generate nucleotide sequence
generate_dna <- function(len, collapse=FALSE) {
  dna <- sample(x=c("A", "T", "G", "C"), size = len, replace = TRUE)
  
  # makes a single element vector
  if (collapse==TRUE){
    paste(dna, collapse = "")
  }
}

#returns a single character string
generate_dna(6, collapse = TRUE)
```

    [1] "GCATGC"

**c.** Create a final version of your function that prints out a FASTA
format sequence with an id line indicating the sequence length

``` r
len <- 90
paste(">length", len, sep="")
```

    [1] ">length90"

``` r
#randomly generate nucleotide sequence and return a single character string
generate_dna <- function(len, fasta = TRUE) {
  dna <- sample(x=c("A", "T", "G", "C"), size=len, replace=TRUE)
  
  if(fasta) {
    #combine nucleotides into a single string
    dna <- paste(dna, collapse="")
    #make FASTA line
    id <- paste(">len", len, sep="")
    #combine header and DNA sequence on separate lines
    dna <- paste(id, dna, sep="\n")
    #print DNA sequence in FASTA format
    cat(dna)
  } 
  else {
    return(dna)
  }
}

#returns DNA sequences in FASTA format
generate_dna(9, fasta=T)
```

    >len9
    GCCATCCAC

## Q3. Write a `generate_protein()` function

Write a function generate_protein() that returns a random
peptide/protein sequence of a length specified by the user. For example
generate_protein(6) might return “WQRTAG”. Your function should:

``` r
#randomly generate a protein sequence
generate_protein <- function(len, fasta=F) {

  #create a vector of the 20 amino acids from page1 of lab sheet
  aa <- c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I",
          "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V")

  #randomly select amino acids
  protein <- sample(x=aa, size=len, replace=TRUE)

  if(fasta) {
  #combine amino acids into a single string
  protein <- paste(protein, collapse="")
  
  #create FASTA header with sequence length
  id <- paste(">len", len, sep="")
  protein <- paste(id, protein, sep="\n")
  #print protein sequence in FASTA format
  cat(protein)
  }
  return(protein)
}
```

``` r
x <- generate_protein(6, fasta=T)
```

    >len6
    YTMPRH

## Q4. Generate random protein sequences of length 6 to 13

Adapt and use your generate_protein() function to generate a series of
random protein sequences ranging from 6 to 13 amino acids in length (one
sequence per length). Take advantage of the base R function for() or
sapply() so that you do not have to call generate_protein() eight times
by hand.

**Be sure to format your results in FASTA format ready to paste or
upload as a query to NCBI BLASTp.**

``` r
#randomly generate a protein sequence
generate_protein <- function(len) {

  #create a vector of the 20 amino acids from page1 of lab sheet
  aa <- c("A", "R", "N", "D", "C", "Q", "E", "G", "H", "I",
                   "L", "K", "M", "F", "P", "S", "T", "W", "Y", "V")

  #randomly select amino acids
  protein <- sample(x=aa, size=len, replace=TRUE)
  #combine amino acids into a single string
  protein <- paste(protein, collapse="")
  #return the protein sequence
  return(protein)
}

#generate protein sequences ranging from 6 to 13 amino acids
for (len in 6:13) {

  #generate a random protein sequence for each length
  protein <- generate_protein(len)

  #create a FASTA header indicating the sequence length
  id <- paste(">len", len, sep="")

  #print the header and protein sequence on separate lines
  cat(id, "\n", protein, "\n", sep="")
}
```

    >len6
    RMKYFE
    >len7
    NEFEDQK
    >len8
    VFTKEELL
    >len9
    DHPVYCGLI
    >len10
    EEVLYPVKHC
    >len11
    QLAGSENFIGW
    >len12
    REHLMKPLQNSI
    >len13
    NPETWRIVINWSQ

## Q5. BLASTp search against nr — are your peptides “unique in nature”?

| Length (aa) | Best hit % identity | Best hit % coverage | Unique? (Y/N) |
|-------------|---------------------|---------------------|---------------|
| 6           | 100                 | 100                 | N             |
| 7           | 100                 | 100                 | N             |
| 8           | 87.50               | 100                 | Y             |
| 9           | 100                 | 89                  | Y             |
| 10          | 100                 | 90                  | Y             |
| 11          | 88.89               | 82                  | Y             |
| 12          | 90                  | 83                  | Y             |
| 13          | 88.89               | 69                  | Y             |

1.  At which sequence length do your randomly generated peptides start
    to look “unique in nature” (i.e. no 100% coverage + 100% identity
    hit)?

    At sequence length 8, my randomly generated peptides start to look
    “unique in nature” because the best BLASTp hit no longer showed both
    100% identity and 100% query coverage..

2.  Speculate why very short random peptides are almost always found in
    nr, while longer ones typically are not. Your answer should refer
    both to the size of the sequence space (20𝐿 for a peptide of length
    𝐿) and to the size of the known protein universe.

    Very short random peptides are more likely to be found in nr because
    there are fewer possible amino acid combinations. The number of
    possible sequences is 20L, where L is the peptide length. As the
    peptide length increases, the number of possible combinations grows
    exponentially. Since the known protein universe contains a large
    number of proteins, short sequences are likely to appear within
    them. However, as peptides get longer, the number of possible
    sequences becomes much larger than the number of sequences
    represented in the known protein universe, making an exact match
    less likely.

## Q6. Connecting your findings to immunology (MHC class II and T-cell activation)

In 3–6 sentences total and using your Q5 data and the reasoning from
Q5b, what do you think this minimum length is and why might it be a bad
design choice for the immune system to present very short peptides?

Based on my Q5 results, I think the minimum peptide length should be
around 8 amino acids because this was the first length that did not have
both 100% identity and 100% query coverage in the BLASTp results. Very
short peptides are more likely to match existing proteins because there
are fewer possible amino acid combinations 20L, and the known protein
universe is very large. It would be a bad design choice for the immune
system to present very short peptides because they could easily match
proteins from our own cells. This could make it harder for the immune
system to distinguish between self and foreign proteins, increasing the
risk of autoimmune reactions.
