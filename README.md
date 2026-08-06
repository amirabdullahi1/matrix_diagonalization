# Embedded Jacobi Matrix Diagonalization (Fixed-Point SVD)
## Build

```sh
make
```
Produces the `svd` binary. (The Makefile already targets the Cortex-A7:
`-mcpu=cortex-a7 -mfpu=neon-vfpv4 -mfloat-abi=hard`.)

## Run

**Built-in test matrix:**
```sh
./svd            # or: make run
```

**Your own matrix from a file:**
```sh
./svd mymatrix.txt
```

### Input file format
Each entry must be a whole number in the 12-bit signed range **[-2048, 2047]**.

```
 1024  -512   777  -311   126  2047
 -420   140   790  -530  -880   333
-2048  -100   450   900  1500 -1234
  340   160   380  -190  -640   512
  720  1980 -1750   210   -55  -900
 -333   888 -1234  2047 -2048   101
```

### Output
The program prints the input matrix, the singular values (descending), the U
and V factors, the reconstructed matrix, and a self-check:

```
Reconstruction error ||M - U*Sigma*V^T||_F = 43.52  (0.71% of ||M||)
VALIDATION: PASS
```
`VALIDATION: PASS` means the decomposition reconstructs the input to within 2%
of its norm. (Accuracy is calibrated for the intended 12-bit magnitude range;
very small-valued matrices lose precision because M is stored as integers.)

## Run the test suite

```sh
make test
```
Runs every `tests/input*.txt` through `svd` and diffs the output against the
matching `tests/expected*.txt`, printing `PASS`/`FAIL` per case:

```
PASS  tests/input1.txt
PASS  tests/input2_symmetric.txt
PASS  tests/input3_diagonal.txt
PASS  tests/input4_moderate.txt
PASS  tests/input5_large.txt
-- 5 passed, 0 failed --
```

To add a case: drop `tests/inputN.txt` in, generate its reference with
`./svd tests/inputN.txt > tests/expectedN.txt`, and `make test` will include it.

## Clean up
```sh
make clean
```
