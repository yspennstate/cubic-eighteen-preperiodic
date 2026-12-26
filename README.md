# A cubic rational map with eighteen rational preperiodic points

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25167885.svg)](https://doi.org/10.5281/zenodo.25167885)

Author: Yitzchak Shmalo, The Hebrew University of Jerusalem.

Archived on Zenodo: https://doi.org/10.5281/zenodo.25167885

## Abstract

We give a rational map of degree three over the rational numbers that has at least eighteen rational preperiodic points and is not conjugate to a polynomial over the algebraic closure. The largest number recorded in Hutz's database of extreme examples for such maps is thirteen. The map is constant on the orbits of the fractional linear transformation $x\mapsto1/(1-x)$ of order three, so it factors through the quotient of the projective line by this group. Its rational preperiodic points come in triples, one triple for each rational preperiodic point of an induced map on the quotient line whose fiber is rational, and six such points give the eighteen.

## Files

- `cubic-eighteen-preperiodic.tex`, [`cubic-eighteen-preperiodic.pdf`](cubic-eighteen-preperiodic.pdf): the paper.
- `verify.py`: exact check of the degree, the six fibers, forward invariance of the eighteen points and their depths (Python 3); output in `VERIFY.log`.
- `cyclic_search.py`: the exact search over maps of the form M(q(x)) that produced the example; output in `CYCLIC_SEARCH.log`.

The question is from B. Hutz, *Dynabase: a database of extreme examples in arithmetic dynamics*, arXiv:2611.26727, Tables 4 and 8.
