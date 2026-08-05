/*
 * svd_main.c  --  Two-sided Jacobi SVD, cyclic-by-rows (FIXED-POINT driver).
 *
 * Usage:
 *   ./svd                 decompose the built-in 6x6 test matrix
 *   ./svd input.txt       decompose the 6x6 matrix read from input.txt
 *
 * Input file format: 36 whitespace-separated integers (6 rows x 6 columns),
 * each a 12-bit signed value in [-2048, 2047].
 *
 * The program prints the singular values, the U and V factors, the
 * reconstructed U*Sigma*V^T, and a self-check: the Frobenius reconstruction
 * error relative to the input norm (PASS if under 2%). Because the check is
 * intrinsic (it compares U*Sigma*V^T against the input), it validates any
 * matrix without a stored reference.
 *
 * Fixed-point layout:  M = raw int (Q0),  U,V = Q11,  factors = Q11.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "svd_common.h"

#define Q11_ONE      (1 << TRIG_SHIFT)   // 1.0 in Q11 == 2048
#define RECON_TOL    0.02                 // PASS if reconstruction error < 2% of ||M||

static void identity_q11(mat_t A)
{
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            A[i][j] = (i == j) ? Q11_ONE : 0;
}

static void mat_copy(mat_t dst, const mat_t src)
{
    memcpy(dst, src, sizeof(mat_t));
}

static void mat_print_int(const char *label, const mat_t A)
{
    printf("%s =\n", label);
    for (int i = 0; i < N; i++) {
        printf("  ");
        for (int j = 0; j < N; j++)
            printf("%8d ", A[i][j]);
        printf("\n");
    }
    printf("\n");
}

// Largest |off-diagonal| element; drives the convergence test.
static int max_offdiagonal(const mat_t A)
{
    int m = 0;
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            if (i != j) {
                int v = A[i][j] < 0 ? -A[i][j] : A[i][j];
                if (v > m) m = v;
            }
    return m;
}

static void jacobi_rotate(mat_t M, mat_t U, mat_t V, int p, int q)
{
    const int16_t b = M[p][q];
    const int16_t c = M[q][p];
    if (b == 0 && c == 0)          // already zero -> identity rotation
        return;
    int16_t cl, sl, cr, sr;
    compute_rotation_factors(M[p][p], b, c, M[q][q], &cl, &sl, &cr, &sr); // trig half
    apply_rotations(M, U, V, p, q, cl, sl, cr, sr);                       // rotation half
}

static int svd_jacobi(mat_t M, mat_t U, mat_t V)
{
    identity_q11(U);
    identity_q11(V);
    int sweep, prev_off = 32767;
    for (sweep = 1; sweep <= MAX_SWEEPS; sweep++) {
        for (int p = 0; p < N - 1; p++)
            for (int q = p + 1; q < N; q++)
                jacobi_rotate(M, U, V, p, q);
        const int off = max_offdiagonal(M);
        if (off <= OFFDIAG_EPS || off >= prev_off)   // converged or hit fixed-point floor
            break;
        prev_off = off;
    }
    return sweep;
}

// Force non-negative singular values: flip sign of column k of U if m_kk < 0.
static void normalize_singular_values(mat_t M, mat_t U)
{
    for (int k = 0; k < N; k++)
        if (M[k][k] < 0) {
            M[k][k] = -M[k][k];
            for (int i = 0; i < N; i++)
                U[i][k] = -U[i][k];
        }
}

// Sort singular values descending; apply the same column permutation to U, V.
static void sort_singular_values(mat_t M, mat_t U, mat_t V)
{
    for (int i = 0; i < N - 1; i++) {
        int max_idx = i;
        for (int j = i + 1; j < N; j++)
            if (M[j][j] > M[max_idx][max_idx])
                max_idx = j;
        if (max_idx != i) {
            int16_t tmp = M[i][i];
            M[i][i] = M[max_idx][max_idx];
            M[max_idx][max_idx] = tmp;
            for (int k = 0; k < N; k++) {
                tmp = U[k][i]; U[k][i] = U[k][max_idx]; U[k][max_idx] = tmp;
                tmp = V[k][i]; V[k][i] = V[k][max_idx]; V[k][max_idx] = tmp;
            }
        }
    }
}

// Frobenius norm of the original matrix (for the relative reconstruction check).
static double frobenius_norm(const mat_t A)
{
    double s = 0.0;
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            s += (double)A[i][j] * (double)A[i][j];
    return sqrt(s);
}

// Reconstruct U * Sigma * V^T (U,V in Q11, Sigma raw) and return ||M_orig - it||_F.
static double reconstruction_error(const mat_t M_orig,
                                   const mat_t U, const mat_t Sigma,
                                   const mat_t V)
{
    const double denom = (double)Q11_ONE * (double)Q11_ONE;
    double err = 0.0;
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            double s = 0.0;
            for (int k = 0; k < N; k++)
                s += (double)U[i][k] * (double)Sigma[k][k] * (double)V[j][k];
            s /= denom;
            double d = (double)M_orig[i][j] - s;
            err += d * d;
        }
    return sqrt(err);
}

static void print_reconstruction(const mat_t U, const mat_t Sigma, const mat_t V)
{
    const double denom = (double)Q11_ONE * (double)Q11_ONE;
    printf("Reconstructed U*Sigma*V^T (rounded) =\n");
    for (int i = 0; i < N; i++) {
        printf("  ");
        for (int j = 0; j < N; j++) {
            double s = 0.0;
            for (int k = 0; k < N; k++)
                s += (double)U[i][k] * (double)Sigma[k][k] * (double)V[j][k];
            printf("%8ld ", lround(s / denom));
        }
        printf("\n");
    }
    printf("\n");
}

// Read 36 integers (6x6) from a file into M. Returns 0 on success.
static int read_matrix(const char *path, mat_t M)
{
    FILE *f = fopen(path, "r");
    if (!f) {
        fprintf(stderr, "error: cannot open input file '%s'\n", path);
        return -1;
    }
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++) {
            int v;
            if (fscanf(f, "%d", &v) != 1) {
                fprintf(stderr, "error: '%s' must contain %d integers (6x6)\n",
                        path, N * N);
                fclose(f);
                return -1;
            }
            M[i][j] = (int16_t)v;
        }
    fclose(f);
    return 0;
}

int main(int argc, char *argv[])
{
    mat_t M_orig;

    if (argc > 1) {
        if (read_matrix(argv[1], M_orig) != 0)
            return 1;
    } else {
        // Built-in default 6x6 test matrix (12-bit signed values).
        static const int16_t def[N][N] = {
            {  1024,  -512,   777,  -311,   126,  2047 },
            {  -420,   140,   790,  -530,  -880,   333 },
            { -2048,  -100,   450,   900,  1500, -1234 },
            {   340,   160,   380,  -190,  -640,   512 },
            {   720,  1980, -1750,   210,   -55,  -900 },
            {  -333,   888, -1234,  2047, -2048,   101 }
        };
        memcpy(M_orig, def, sizeof(mat_t));
    }

    // Enforce the 12-bit input constraint from the spec.
    for (int i = 0; i < N; i++)
        for (int j = 0; j < N; j++)
            if (M_orig[i][j] < INPUT_MIN || M_orig[i][j] > INPUT_MAX) {
                fprintf(stderr, "error: M[%d][%d] = %d outside 12-bit range [%d, %d]\n",
                        i, j, M_orig[i][j], INPUT_MIN, INPUT_MAX);
                return 1;
            }

    mat_t M, U, V;
    mat_copy(M, M_orig);

    mat_print_int("Input matrix M", M_orig);

    const int sweeps = svd_jacobi(M, U, V);
    printf("Converged in %d sweep(s).\n\n", sweeps);

    normalize_singular_values(M, U);
    sort_singular_values(M, U, V);

    printf("Singular values (descending):\n");
    for (int k = 0; k < N; k++)
        printf("  sigma[%d] = %d\n", k, M[k][k]);
    printf("\n");

    mat_print_int("U (Q11 = value x 2048)", U);
    mat_print_int("V (Q11 = value x 2048)", V);
    print_reconstruction(U, M, V);
    mat_print_int("Original M (should match the reconstruction)", M_orig);

    const double err  = reconstruction_error(M_orig, U, M, V);
    const double norm = frobenius_norm(M_orig);
    const double rel  = (norm > 0.0) ? err / norm : 0.0;
    printf("Reconstruction error ||M - U*Sigma*V^T||_F = %.2f  (%.2f%% of ||M||)\n",
           err, 100.0 * rel);
    printf("VALIDATION: %s\n", (rel < RECON_TOL) ? "PASS" : "FAIL");

    return 0;
}
