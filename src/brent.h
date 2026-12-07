/*  brent.h: Brent's minimizers (see brent.c for origin and license). */
#ifndef BRENT_H
#define BRENT_H

/* Objective function: returns f(x); data is the caller's context pointer. */
typedef double (*MinimizeFxn) (double *x, void *data);

/* Minimize f on [a, b] to tolerance eps*|x| + t. Sets *x to the minimizer, returns f(*x). */
double local_min (double a, double b, double eps, double t, MinimizeFxn f, double *x, void *data);

/* Minimize f over n variables from the starting point x (overwritten with the minimizer),
   with tolerance t0, maximum step size h0, and at most max_iterations main-loop passes.
   Returns f at the minimizer. */
double praxis (double t0, double h0, int n, double x[], MinimizeFxn f, void *data, int max_iterations);

#endif
