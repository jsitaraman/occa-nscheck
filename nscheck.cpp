// OCCA-based nscheck mini-app
// Verifies accuracy of inviscid and viscous RHS
// Converted from CART-P tests/src/nscheck.f90
//
// All arrays use column storage: arr[j + k*jmax + l*jmax*kmax + field*npts]
// (field index is slowest varying)

#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <chrono>

#include "mms.hpp"
#include "nscheck_rhs.hpp"

int main(int argc, char** argv) {

  // --- Read input parameters ---
  int fluxOrder = 2, dissOrder = 4, viscOrder = 4;
  double dissCoef = 0.5;
  char scheme[64] = "central";
  char reconstruction[64] = "muscl";

  // Parse simple key=value from stdin (namelist-like)
  // Or read from file if provided
  FILE* fp = stdin;
  if (argc > 1) {
    fp = fopen(argv[1], "r");
    if (!fp) {
      fprintf(stderr, "Cannot open input file: %s\n", argv[1]);
      return 1;
    }
  }

  char line[256];
  while (fgets(line, sizeof(line), fp)) {
    // Skip namelist markers and comments
    if (line[0] == '&' || line[0] == '/' || line[0] == '!' || line[0] == '#')
      continue;
    // Parse key=value pairs (comma or newline separated)
    char* tok = strtok(line, ",\n");
    while (tok) {
      char key[64], val[64];
      if (sscanf(tok, " %[a-zA-Z_]=%s", key, val) == 2) {
        // Strip quotes from string values
        char* p = val;
        if (*p == '\'') p++;
        char* e = p + strlen(p) - 1;
        if (*e == '\'') *e = '\0';

        if (strcmp(key, "fluxOrder") == 0)       fluxOrder = atoi(p);
        else if (strcmp(key, "dissOrder") == 0)   dissOrder = atoi(p);
        else if (strcmp(key, "dissCoef") == 0)    dissCoef = atof(p);
        else if (strcmp(key, "scheme") == 0)      strncpy(scheme, p, 63);
        else if (strcmp(key, "reconstruction") == 0) strncpy(reconstruction, p, 63);
        else if (strcmp(key, "viscOrder") == 0)   viscOrder = atoi(p);
      }
      tok = strtok(nullptr, ",\n");
    }
  }
  if (fp != stdin) fclose(fp);

  printf("&inputs\n");
  printf("  fluxOrder=%d, dissOrder=%d, dissCoef=%g\n", fluxOrder, dissOrder, dissCoef);
  printf("  scheme='%s', reconstruction='%s', viscOrder=%d\n", scheme, reconstruction, viscOrder);
  printf("/\n");

  // --- MMS parameters ---
  double gamma = 1.4;
  double fsmach = 0.5;
  double rey = 1000.0;
  double pr = 0.72;
  double prtr = 0.9;

  MMSParams mp;
  mp.gamma = gamma;
  mp.pr = pr;
  mp.prtr = prtr;
  mp.rey = rey;
  mp.init();

  int jmax = 40, kmax = 40, lmax = 40;
  int nq = 6, nvar = 5;

  double error[3], errold[3], slope[3];
  double dxold_saved = 0.0;

  for (int p = 0; p < 10; p++) {
    int npts = jmax * kmax * lmax;

    // Allocate arrays (column storage)
    double* q         = new double[npts * nq];
    double* rhs       = new double[npts * nq];
    double* x         = new double[npts * 3];
    double* qwork     = new double[npts * 9];
    double* rhsexact  = new double[npts * nq];
    double* spec      = new double[npts];
    double* rhsv      = new double[npts * nq];
    double* rhsvexact = new double[npts * nq];
    double* tm        = new double[npts * 3];

    double xlim = 1.0, ylim = 1.0, zlim = 1.0;
    double dx = xlim / jmax;
    double dy = ylim / kmax;
    double dz = zlim / lmax;
    double vol = dx * dy * dz;

    memset(tm, 0, npts*3*sizeof(double));
    memset(rhs, 0, npts*nq*sizeof(double));
    memset(rhsexact, 0, npts*nq*sizeof(double));
    memset(rhsv, 0, npts*nq*sizeof(double));
    memset(rhsvexact, 0, npts*nq*sizeof(double));
    memset(qwork, 0, npts*9*sizeof(double));

    // Initialize grid and MMS solution
    for (int l = 0; l < lmax; l++)
      for (int k = 0; k < kmax; k++)
        for (int j = 0; j < jmax; j++) {
          int idx = j + k*jmax + l*jmax*kmax;
          double xc = j * dx;
          double yc = k * dy;
          double zc = l * dz;
          x[idx]           = xc;
          x[idx + npts]    = yc;
          x[idx + 2*npts]  = zc;

          double qq[5];
          getqreal(qq, xc, yc, zc, gamma);
          for (int n = 0; n < 5; n++)
            q[idx + n*npts] = qq[n];
          q[idx + 5*npts] = 0.0; // 6th variable
        }

    // --- Compute inviscid RHS ---
    auto t1 = std::chrono::high_resolution_clock::now();
    if (strcmp(scheme, "central") == 0) {
      inviscidRHSunified(nq, nvar, gamma, q, rhs, spec, tm,
                         dx, dy, dz, jmax, kmax, lmax,
                         fluxOrder, dissOrder, dissCoef);
    } else {
      inviscidRHS_upwind(nq, nvar, gamma, q, rhs, spec, tm,
                         dx, dy, dz, jmax, kmax, lmax,
                         reconstruction);
    }
    auto t2 = std::chrono::high_resolution_clock::now();

    // Exact inviscid divergence
    inviscidDivergence(x, rhsexact, nq, jmax, kmax, lmax, gamma, mp.eps);

    // --- Compute viscous RHS ---
    auto t3 = std::chrono::high_resolution_clock::now();
    viscousRHS(rey, pr, prtr, nq, nvar, gamma, q, qwork, rhsv,
               dx, dy, dz, jmax, kmax, lmax, std::min(4, viscOrder));
    auto t4 = std::chrono::high_resolution_clock::now();

    // Exact viscous divergence
    viscousDivergence(x, rhsvexact, nq, jmax, kmax, lmax, mp);

    // --- Compute error (inf-norm in interior) ---
    error[0] = error[1] = error[2] = 0.0;
    // Interior: skip 3 cells on each side (matching Fortran j=4..jmax-3, 1-based -> 3..jmax-4 0-based)
    for (int l = 3; l < lmax-3; l++)
      for (int k = 3; k < kmax-3; k++)
        for (int j = 3; j < jmax-3; j++)
          for (int n = 0; n < 5; n++) {
            int idx = j + k*jmax + l*jmax*kmax;
            double e1 = rhs[idx + n*npts]/vol - rhsexact[idx + n*npts];
            double e2 = rhsv[idx + n*npts]/vol - rhsvexact[idx + n*npts];
            error[0] = std::max(error[0], fabs(e1));
            error[1] = std::max(error[1], fabs(e2));
            error[2] = std::max(error[2], fabs(e1 + e2));
          }

    double dt_inv = std::chrono::duration<double>(t2 - t1).count();
    double dt_vis = std::chrono::duration<double>(t4 - t3).count();

    if (p > 0) {
      for (int i = 0; i < 3; i++)
        slope[i] = (log(errold[i]) - log(error[i])) / (log(dxold_saved) - log(dx));

      printf("%8.4f %8.4f %8.4f  %10.3e %10.3e %10.3e  %10.3e %10.3e %10.3e\n",
             slope[0], slope[1], slope[2],
             error[0], error[1], error[2],
             dt_inv/(nvar*(double)npts), dt_vis/(nvar*(double)npts),
             (dt_inv+dt_vis)/(nvar*(double)npts));
    } else {
      printf("\nAccuracy check for Navier-Stokes discretization, storage=column\n");
      printf("Timing is reported as time per node per field\n\n");
      printf("====================================================================================================\n");
      printf("  invisc    visc overall   invisc       visc    overall   invisc       visc    overall\n");
      printf("   order   order   order    error      error      error     time       time       time\n");
      printf("====================================================================================================\n");
    }

    for (int i = 0; i < 3; i++) errold[i] = error[i];
    dxold_saved = dx;

    delete[] q;
    delete[] rhs;
    delete[] x;
    delete[] qwork;
    delete[] rhsexact;
    delete[] spec;
    delete[] rhsv;
    delete[] rhsvexact;
    delete[] tm;

    jmax = (int)(jmax * 1.1);
    kmax = (int)(kmax * 1.1);
    lmax = (int)(lmax * 1.1);
  }

  return 0;
}
