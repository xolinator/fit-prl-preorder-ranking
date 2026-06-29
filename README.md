# fit-prl-preorder-ranking

> Parallel preorder numbering of binary-tree vertices via the Euler tour + list ranking (OpenMPI).

## Overview
Computes the **preorder rank of every vertex** of a binary tree in parallel (course **PRL – Parallel and Distributed Algorithms**, project 2). It builds the **Euler tour** of the tree, applies **parallel list ranking** over the tour, and derives each node's preorder position — all distributed across MPI processes (one edge per process).

## Tech
C++, **OpenMPI**.

## Run
```sh
./test.sh ABCDE      # input = tree given as a node string
```
See `xgolec00.pdf` for the algorithm and complexity analysis.

---

*Coursework from FIT VUT / BUT Brno — Faculty of Information Technology. Author: Oliver Golec (`xgolec00`).*
