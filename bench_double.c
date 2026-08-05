/*
 * bench_double.c -- reproduces Table 1 (double-precision rotation kernel).
 *
 * The production svd_rotate.c is now fixed-point, so the historical double
 * variants (rolled baseline, unrolled, software-pipelined) live here as a
 * standalone benchmark. Times each over 5M calls and reports ns/call.
 *
 * Build + run:  make double
 * Instruction counts: the target also disassembles to bench_double.s -- count
 * the instructions in each rot_* function to reproduce the 76 / 207 figures.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

#define N 6
#define ITERS 5000000L
typedef double mat_t[N][N];

/* ---- baseline: rolled loops (matches the original apply_rotations) ---- */
__attribute__((noinline))
static void rot_baseline(mat_t M, mat_t U, mat_t V, int p, int q,
                         double cl, double sl, double cr, double sr)
{
    for (int k = 0; k < N; k++) { double mp=M[p][k], mq=M[q][k]; M[p][k]=cl*mp-sl*mq; M[q][k]=sl*mp+cl*mq; }
    for (int k = 0; k < N; k++) { double mp=M[k][p], mq=M[k][q]; M[k][p]=cr*mp-sr*mq; M[k][q]=sr*mp+cr*mq; }
    for (int k = 0; k < N; k++) { double up=U[k][p], uq=U[k][q]; U[k][p]=cl*up-sl*uq; U[k][q]=sl*up+cl*uq; }
    for (int k = 0; k < N; k++) { double vp=V[k][p], vq=V[k][q]; V[k][p]=cr*vp-sr*vq; V[k][q]=sr*vp+cr*vq; }
}

/* ---- unrolled: #pragma GCC unroll 6 on each loop ---- */
__attribute__((noinline))
static void rot_unrolled(mat_t M, mat_t U, mat_t V, int p, int q,
                         double cl, double sl, double cr, double sr)
{
    #pragma GCC unroll 6
    for (int k = 0; k < N; k++) { double mp=M[p][k], mq=M[q][k]; M[p][k]=cl*mp-sl*mq; M[q][k]=sl*mp+cl*mq; }
    #pragma GCC unroll 6
    for (int k = 0; k < N; k++) { double mp=M[k][p], mq=M[k][q]; M[k][p]=cr*mp-sr*mq; M[k][q]=sr*mp+cr*mq; }
    #pragma GCC unroll 6
    for (int k = 0; k < N; k++) { double up=U[k][p], uq=U[k][q]; U[k][p]=cl*up-sl*uq; U[k][q]=sl*up+cl*uq; }
    #pragma GCC unroll 6
    for (int k = 0; k < N; k++) { double vp=V[k][p], vq=V[k][q]; V[k][p]=cr*vp-sr*vq; V[k][q]=sr*vp+cr*vq; }
}

/* ---- software-pipelined: prefetch iteration k+1 while computing k ---- */
__attribute__((noinline))
static void rot_pipelined(mat_t M, mat_t U, mat_t V, int p, int q,
                          double cl, double sl, double cr, double sr)
{
    double a=M[p][0], b=M[q][0];
    for (int k=0;k<N-1;k++){ double an=M[p][k+1],bn=M[q][k+1]; M[p][k]=cl*a-sl*b; M[q][k]=sl*a+cl*b; a=an; b=bn; }
    M[p][N-1]=cl*a-sl*b; M[q][N-1]=sl*a+cl*b;
    double c0=M[0][p], d0=M[0][q];
    for (int k=0;k<N-1;k++){ double cn=M[k+1][p],dn=M[k+1][q]; M[k][p]=cr*c0-sr*d0; M[k][q]=sr*c0+cr*d0; c0=cn; d0=dn; }
    M[N-1][p]=cr*c0-sr*d0; M[N-1][q]=sr*c0+cr*d0;
    double up=U[0][p], uq=U[0][q];
    for (int k=0;k<N-1;k++){ double un=U[k+1][p],vn=U[k+1][q]; U[k][p]=cl*up-sl*uq; U[k][q]=sl*up+cl*uq; up=un; uq=vn; }
    U[N-1][p]=cl*up-sl*uq; U[N-1][q]=sl*up+cl*uq;
    double vp=V[0][p], vq=V[0][q];
    for (int k=0;k<N-1;k++){ double vn=V[k+1][p],wn=V[k+1][q]; V[k][p]=cr*vp-sr*vq; V[k][q]=sr*vp+cr*vq; vp=vn; vq=wn; }
    V[N-1][p]=cr*vp-sr*vq; V[N-1][q]=sr*vp+cr*vq;
}

int main(int argc, char *argv[])
{
    /* Iteration count: default ITERS for timing; pass a small value (e.g. 100)
     * for a fast Callgrind instruction-count run -- per-call cost is identical. */
    const long iters = (argc > 1) ? atol(argv[1]) : ITERS;

    mat_t M,U,V;
    for (int i=0;i<N;i++) for (int j=0;j<N;j++){ M[i][j]=(i==j)?100.0:1.0; U[i][j]=V[i][j]=(i==j)?1.0:0.0; }
    const double cl=cos(0.01), sl=sin(0.01), cr=cos(0.013), sr=sin(0.013);

    mat_t A,B,C;
    struct timespec t0,t1;
    #define RESET() do{ for(int i=0;i<N;i++)for(int j=0;j<N;j++){A[i][j]=M[i][j];B[i][j]=U[i][j];C[i][j]=V[i][j];} }while(0)
    /* direct call (no function pointer) so the ratio matches the original bench.c */
    #define TIME(FN) ({ RESET(); clock_gettime(CLOCK_MONOTONIC,&t0); \
        for (long i=0;i<iters;i++) FN(A,B,C,0,1,cl,sl,cr,sr); \
        clock_gettime(CLOCK_MONOTONIC,&t1); \
        ((t1.tv_sec-t0.tv_sec)*1e9+(t1.tv_nsec-t0.tv_nsec))/(double)iters; })

    double tb = TIME(rot_baseline);
    double tu = TIME(rot_unrolled);
    double tp = TIME(rot_pipelined);

    printf("baseline (rolled)     : %.2f ns/call\n", tb);
    printf("unrolled (#pragma 6)  : %.2f ns/call  (%.2fx)\n", tu, tb/tu);
    printf("software pipelined    : %.2f ns/call  (%.2fx)\n", tp, tb/tp);

    double s=0; for(int i=0;i<N;i++)for(int j=0;j<N;j++) s+=A[i][j]+B[i][j]+C[i][j];
    printf("checksum (ignore): %.3f\n", s);
    return 0;
}
