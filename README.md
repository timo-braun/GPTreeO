# GPTreeO

<!-- badges: start -->
[![CRAN release](https://www.r-pkg.org/badges/version/GPTreeO)](cran.r-project.org/package=GPTreeO)
[![R-CMD-check](https://github.com/timo-braun/GPTreeO/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/timo-braun/GPTreeO/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

The R package **GPTreeO** implements and extends the Dividing Local Gaussian Process 
    algorithm by [Lederer et al. (2020)](https://doi.org/10.48550/arXiv.2006.09446). Its
    main use case is in online learning where it is used to train a network of
    local GPs (referred to as tree) by cleverly partitioning the input space. 
    In contrast to a single GP, **GPTreeO** is able to deal with larger amounts of
    data. The package includes methods to create the tree and set its
    parameter, incorporating data points from a data stream as well as making
    joint predictions based on all relevant local GPs.

For the python implementation, check out the [pygptreeo](https://github.com/anderkve/pygptreeo) package.

## Installation

You can install the stable version on
[CRAN](https://cran.r-project.org/package=GPTreeO):

```r
install.packages('GPTreeO')
```

## Usage

We show the use case of **GPTreeO** based on a modified toy data set from Higdon (2002). 
```{r}
library(GPTreeO)

set.seed(42)

X <- matrix(runif(200), ncol = 2)
colnames(X) <- c("X1", "X2")
target <- function(x) list(y = mean(sin(2*pi*x) + 0.2*sin(8*pi*x) + 0.1*rnorm(1)), 
                           y_var = 0.1**2)
```

Next, we initialize a tree with up to 50 points per local GP and default values otherwise by using `GPTree$new`:
```{r}
gptree <- GPTree$new(Nbar = 50)
```

For the purpose of this example, we simulate the data stream through a simple for loop.
In actual applications, the input stream comes from e.g. a differential evolutionary scanner.
Note that **GPTreeO** only trains on the data stream and does not influence it in any way.

We follow the procedure in the [associated paper](https://doi.org/10.48550/arXiv.2410.01024), thus letting the tree make a prediction
first using `joint_prediction`, before we update the tree with the point with `update`:
```{r}
predictions <- NULL

for (i in 1:nrow(X)) {
  x <- X[i,]
  predictions <- rbind(gptree$joint_prediction(x), predictions)
  target_output <- target(x)
  gptree$update(x, target_output$y, target_output$y_var) 
}
```

## License

This package is free and open source software, licensed under the MIT license + LICENSE file.
