/*
 * bench_svd.c -- full-SVD instruction-count harness for Callgrind.
 *
 * Runs a number of COMPLETE decompositions using the real trig
 * (svd_angles_final.c) and rotation (svd_rotate.c) code, so Callgrind can
 * report the instruction count of one whole SVD -- not just a single kernel.
 * The sweep loop mirrors the driver in svd_main.c (early-stop convergence).
 *
 * Build + run under Callgrind:  make csvd
 * Per-SVD instructions = total "I refs" reported by Callgrind / number of reps.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "svd_common.h"

#define Q11_ONE (1 << TRIG_SHIFT)

static void identity_q11(mat_t A)
{
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            A[i][j] = (i == j) ? Q11_ONE : 0;
}

static int max_offdiagonal(const mat_t A)
{
    int m = 0;
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            if (i != j) { int v = A[i][j] < 0 ? -A[i][j] : A[i][j]; if (v > m) m = v; }
    return m;
}

static void jacobi_rotate(mat_t M, mat_t U, mat_t V, int p, int q)
{
    const int16_t b = M[p][q], c = M[q][p];
    if (b == 0 && c == 0) return;
    int16_t cl, sl, cr, sr;
    compute_rotation_factors(M[p][p], b, c, M[q][q], &cl, &sl, &cr, &sr); // real trig
    apply_rotations(M, U, V, p, q, cl, sl, cr, sr);                       // real rotation
}

static int svd_jacobi(mat_t M, mat_t U, mat_t V)
{
    identity_q11(U);
    identity_q11(V);
    int sweep, prev = 32767;
    for (sweep = 1; sweep <= MAX_SWEEPS; sweep++) {
        for (int p = 0; p < N - 1; p++)
            for (int q = p + 1; q < N; q++)
                jacobi_rotate(M, U, V, p, q);
        int off = max_offdiagonal(M);
        if (off <= OFFDIAG_EPS || off >= prev) break;
        prev = off;
    }
    return sweep;
}

int main(int argc, char *argv[])
{
    long reps = (argc > 1) ? atol(argv[1]) : 100;

    mat_t M_orig = {
        {  1024,  -512,   777,  -311,   126,  2047 },
        {  -420,   140,   790,  -530,  -880,   333 },
        { -2048,  -100,   450,   900,  1500, -1234 },
        {   340,   160,   380,  -190,  -640,   512 },
        {   720,  1980, -1750,   210,   -55,  -900 },
        {  -333,   888, -1234,  2047, -2048,   101 }
    };

    mat_t M, U, V;
    volatile long sink = 0;
    for (long r = 0; r < reps; r++) {
        memcpy(M, M_orig, sizeof(mat_t));
        int s = svd_jacobi(M, U, V);
        sink += s + M[0][0] + U[0][0] + V[0][0];   // stop dead-code elimination
    }
    printf("ran %ld full SVDs; sink=%ld\n", reps, sink);
    return 0;
}
