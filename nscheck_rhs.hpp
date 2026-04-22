// Host-side RHS routines for nscheck mini-app
// Converted from CART-P Fortran: inviscidRHSunified, inviscidRHS_upwind, viscousRHS
// All arrays use column storage: arr[j + k*jmax + l*jmax*kmax + field*npts]
#pragma once
#include <cmath>
#include <cstdlib>
#include <algorithm>
#include <cstring>

// ============================================================================
// WENO5 function
// ============================================================================
static inline double weno5(double a, double b, double c, double d, double e) {
  const double b1 = 13.0/12.0;
  const double b2 = 1.0/6.0;
  const double epsw = 1.0e-6;
  double djm1 = a - 2.0*b + c;
  double ejm1 = a - 4.0*b + 3.0*c;
  double dj   = b - 2.0*c + d;
  double ej   = b - d;
  double djp1 = c - 2.0*d + e;
  double ejp1 = 3.0*c - 4.0*d + e;
  double dis0 = b1*djm1*djm1 + 0.25*ejm1*ejm1 + epsw;
  double dis1 = b1*dj*dj + 0.25*ej*ej + epsw;
  double dis2 = b1*djp1*djp1 + 0.25*ejp1*ejp1 + epsw;
  double q30 = 2.0*a - 7.0*b + 11.0*c;
  double q31 = -b + 5.0*c + 2.0*d;
  double q32 = 2.0*c + 5.0*d - e;
  double d01 = dis0/dis1;
  double d02 = dis0/dis2;
  double a1ba0 = 6.0*d01;
  double a2ba0 = 3.0*d02;
  double w0 = 1.0/(1.0 + a1ba0 + a2ba0);
  double w1 = a1ba0*w0;
  double w2 = 1.0 - w0 - w1;
  return b2*(w0*q30 + w1*q31 + w2*q32);
}

// minmod limiter
static inline double ammd(double fl, double fr) {
  return 0.5*(copysign(1.0, fl) + copysign(1.0, fr)) * std::min(fabs(fl), fabs(fr));
}

// ============================================================================
// MUSCL reconstruction (Koren's differentiable limiter, 3rd order)
// f[nvar][mdim] -> ql[nvar][mdim], qr[nvar][mdim]
// ============================================================================
static void muscld(const double* f, double* ql, double* qr,
                   int is, int imax, double th, double qt, double eps,
                   int ibmin, int ibmax, int mdim, int nvar) {
  // is,imax: 1-based in Fortran, here 0-based
  if (qt == 0.0) {
    for (int n = 0; n < nvar; n++)
      for (int i = is; i <= imax; i++) {
        ql[n*mdim + i] = f[n*mdim + i];
        qr[n*mdim + i] = f[n*mdim + i];
      }
    return;
  }

  int im = imax - 1;
  double thm = 1.0 - th;
  double thp = 1.0 + th;
  double* f2 = new double[nvar * mdim];

  for (int n = 0; n < nvar; n++) {
    for (int i = is; i <= im; i++)
      f2[n*mdim + i] = f[n*mdim + i+1] - f[n*mdim + i];

    for (int i = is+1; i <= im; i++) {
      double f2i  = f2[n*mdim + i];
      double f2i1 = f2[n*mdim + i-1];
      double a1 = 3.0*(f2i*f2i1 + eps);
      double a2 = 2.0*(f2i - f2i1)*(f2i - f2i1) + a1;
      double f3i = a1/a2;
      double f3qt = qt*f3i;
      ql[n*mdim + i] = f[n*mdim + i] + f3qt*(thm*f2i1 + thp*f2i);
      qr[n*mdim + i] = f[n*mdim + i] - f3qt*(thp*f2i1 + thm*f2i);
    }

    ql[n*mdim + is]   = f[n*mdim + is];
    qr[n*mdim + is]   = f[n*mdim + is];
    ql[n*mdim + imax] = f[n*mdim + imax];
    qr[n*mdim + imax] = f[n*mdim + imax];

    if (ibmin == 2) {
      double f2i  = f[n*mdim + is+1] - f[n*mdim + is];
      double f2i1 = f[n*mdim + is+2] - f[n*mdim + is+1];
      ql[n*mdim + is] = f[n*mdim + is] + 0.5*(f2i*4.0/3.0 - f2i1/3.0);
    }
    if (ibmax == 2) {
      double f2i  = f[n*mdim + imax] - f[n*mdim + imax-1];
      double f2i1 = f[n*mdim + imax-1] - f[n*mdim + imax-2];
      qr[n*mdim + imax] = f[n*mdim + imax] - 0.5*(f2i*4.0/3.0 - f2i1/3.0);
    }
  }

  // Positivity check
  if (ql[0*mdim + is] <= 0.0 || ql[(nvar-1)*mdim + is] <= 0.0)
    for (int n = 0; n < nvar; n++)
      ql[n*mdim + is] = f[n*mdim + is];
  if (qr[0*mdim + imax] <= 0.0 || qr[(nvar-1)*mdim + imax] <= 0.0)
    for (int n = 0; n < nvar; n++)
      qr[n*mdim + imax] = f[n*mdim + imax];

  delete[] f2;
}

// ============================================================================
// WENO5 reconstruction
// f[nvar][mdim] -> ql[nvar][mdim], qr[nvar][mdim]
// ============================================================================
static void fweno(const double* f, double* ql, double* qr,
                  int is, int ie, double th, double qt, double eps,
                  int ibmin, int ibmax, int mdim, int nvar) {
  if (qt == 0.0) {
    for (int n = 0; n < nvar; n++)
      for (int i = is; i <= ie; i++) {
        ql[n*mdim + i] = f[n*mdim + i];
        qr[n*mdim + i] = f[n*mdim + i];
      }
    return;
  }

  int im = ie - 1;
  double* f0   = new double[mdim];
  double* f1   = new double[mdim];
  double* f2   = new double[mdim];
  double* f2m  = new double[mdim];
  double* slope = new double[mdim];

  for (int n = 0; n < nvar; n++) {
    for (int i = is; i <= ie; i++)
      f0[i] = f[n*mdim + i];

    for (int i = is; i <= ie-1; i++)
      f1[i] = f0[i+1] - f0[i];

    for (int i = is+1; i <= ie-1; i++)
      f2[i] = f1[i] - f1[i-1];

    f2[is] = 2.0*f2[is+1] - f2[is+2];
    f2[ie] = 2.0*f2[ie-1] - f2[ie-2];

    if (ibmin == -2) {
      double f0bmin = f0[is];
      double f1bmin = f0[is] - f0bmin;
      f2[is] = f1[is] - f1bmin;
      // f2bmin used below
    }
    double f2bmin = 2.0*f2[is] - f2[is+1];

    if (ibmax == -2) {
      double f0bmax = f0[ie];
      double f1bmax = f0bmax - f0[ie];
      f2[ie] = f1bmax - f1[ie-1];
    }
    double f2bmax = 2.0*f2[ie] - f2[ie-1];

    for (int i = is; i <= ie-1; i++)
      f2m[i] = ammd(f2[i], f2[i+1]);

    // Left boundary
    {
      double at = f1[is] - 0.5*f2m[is];
      slope[is] = ammd(at, 2.0*f1[is]);
      ql[n*mdim + is] = f0[is] + 0.5*slope[is];
    }

    if (ibmin == -2) {
      int i = is;
      double f1bmin = f0[is] - f0[is]; // = 0 per Fortran logic
      double s1  = ammd(f1[i], f1bmin);
      double at  = f1[i] - 0.5*f2m[i];
      double ati1 = f1bmin + 0.5*ammd(f2[i], f2bmin);
      double t1  = ammd(at, ati1);
      slope[i] = copysign(1.0, t1) *
                 std::min(0.5*fabs(at+ati1), std::max(2.0*fabs(s1), fabs(t1)));
      ql[n*mdim + i] = f0[i] + 0.5*slope[i];
    }

    // Right boundary
    {
      double at1 = f1[ie-1] + 0.5*f2m[ie-1];
      slope[ie] = ammd(at1, 2.0*f1[ie-1]);
      qr[n*mdim + ie] = f0[ie] - 0.5*slope[ie];
    }

    if (ibmax == -2) {
      int i = ie;
      double f1bmax = f0[ie] - f0[ie]; // = 0
      double s1  = ammd(f1bmax, f1[i-1]);
      double at  = f1bmax - 0.5*ammd(f2[i-1], f2bmax);
      double ati1 = f1[i-1] + 0.5*f2m[i-1];
      double t1  = ammd(at, ati1);
      slope[i] = copysign(1.0, t1) *
                 std::min(0.5*fabs(at+ati1), std::max(2.0*fabs(s1), fabs(t1)));
      qr[n*mdim + i] = f0[i] - 0.5*slope[i];
    }

    // Sonic-a near boundaries
    int step = std::max(ie - is - 2, 1);
    for (int i = is+1; i <= ie-1; i += step) {
      double at  = f1[i] - 0.5*f2m[i];
      double ati1 = f1[i-1] + 0.5*f2m[i-1];
      double s1 = ammd(f1[i], f1[i-1]);
      double t1 = ammd(at, ati1);
      slope[i] = copysign(1.0, t1) *
                 std::min(0.5*fabs(at+ati1), std::max(2.0*fabs(s1), fabs(t1)));
      ql[n*mdim + i] = f0[i] + 0.5*slope[i];
      qr[n*mdim + i] = f0[i] - 0.5*slope[i];
    }

    // Interior WENO5
    for (int i = is+2; i <= ie-2; i++) {
      ql[n*mdim + i] = weno5(f0[i-2], f0[i-1], f0[i], f0[i+1], f0[i+2]);
      qr[n*mdim + i] = weno5(f0[i+2], f0[i+1], f0[i], f0[i-1], f0[i-2]);
    }
  }

  delete[] f0;
  delete[] f1;
  delete[] f2;
  delete[] f2m;
  delete[] slope;
}

// ============================================================================
// Roe flux solver for Cartesian grids
// ql,qr: primitive (rho,u,v,w,p)[nvar][mdim]
// fl,fr: conservative fluxes[nvar][mdim]
// f: output numerical flux[nvar][mdim]
// idir: 0,1,2 (0-based)
// is,ie: face range (0-based)
// ============================================================================
static void roeflxCart(double gamma, double* f, const double* fl, const double* fr,
                       const double* ql, const double* qr,
                       int idir, double faceArea, const double* faceSpeed,
                       double* spec, int is, int ie, int mdim) {
  double eps = 1.0e-6;
  double gm1 = 0.4; // hardcoded in Fortran: gm1=0.4

  for (int i = is; i <= ie; i++) {
    int i1 = i + 1;

    double rlft = ql[0*mdim + i];
    double ulft = ql[1*mdim + i];
    double vlft = ql[2*mdim + i];
    double wlft = ql[3*mdim + i];
    double plft = ql[4*mdim + i];
    double rlfti = 1.0/rlft;
    double uvwl = 0.5*(ulft*ulft + vlft*vlft + wlft*wlft);
    double elft = plft/gm1 + rlft*uvwl;
    double hlft = (elft + plft)*rlfti;
    double clft = sqrt(gm1*(hlft - uvwl));

    double rrht = qr[0*mdim + i1];
    double urht = qr[1*mdim + i1];
    double vrht = qr[2*mdim + i1];
    double wrht = qr[3*mdim + i1];
    double prht = qr[4*mdim + i1];
    double rrhti = 1.0/rrht;
    double uvwr = 0.5*(urht*urht + vrht*vrht + wrht*wrht);
    double erht = prht/gm1 + rrht*uvwr;
    double hrht = (erht + prht)*rrhti;
    double crht = sqrt(gm1*(hrht - uvwr));

    double rat  = sqrt(rrht*rlfti);
    double rati = 1.0/(rat + 1.0);
    double rav  = rat*rlft;
    double uav  = (rat*urht + ulft)*rati;
    double vav  = (rat*vrht + vlft)*rati;
    double wav  = (rat*wrht + wlft)*rati;
    double hav  = (rat*hrht + hlft)*rati;
    double uvw  = 0.5*(uav*uav + vav*vav + wav*wav);
    double cav  = sqrt(gm1*(hav - uvw));

    double dq1 = rrht - rlft;
    double dq2 = urht - ulft;
    double dq3 = vrht - vlft;
    double dq4 = wrht - wlft;
    double dq5 = prht - plft;

    double rr = faceArea;
    double r4 = (faceSpeed[i] + faceSpeed[i1])*0.5/rr;

    // Normal velocity depends on direction
    double uu;
    double uulft, uurht;
    if (idir == 0) {
      uu = uav;
      uulft = ulft + r4;
      uurht = urht + r4;
    } else if (idir == 1) {
      uu = vav + r4;
      uulft = vlft + r4;
      uurht = vrht + r4;
    } else {
      uu = wav + r4;
      uulft = wlft + r4;
      uurht = wrht + r4;
    }

    double c2  = cav*cav;
    double c2i = 1.0/c2;

    double auu  = fabs(uu);
    double aupc = fabs(uu + cav);
    double aumc = fabs(uu - cav);

    double upclft = uulft + clft;
    double upcrht = uurht + crht;
    double umclft = uulft - clft;
    double umcrht = uurht - crht;

    // Entropy fix
    double dauu = 4.0*(uurht - uulft) + eps;
    double dauus = std::max(dauu, 0.0);
    if (auu <= 0.5*dauus) auu = auu*auu/dauu + 0.25*dauu;
    double daupc = 4.0*(upcrht - upclft) + eps;
    double daupcs = std::max(daupc, 0.0);
    if (aupc <= 0.5*daupcs) aupc = aupc*aupc/daupc + 0.25*daupc;
    double daumc = 4.0*(umcrht - umclft) + eps;
    double daumcs = std::max(daumc, 0.0);
    if (aumc <= 0.5*daumcs) aumc = aumc*aumc/daumc + 0.25*daumc;

    spec[i] = std::max({auu, aupc, aumc}) * rr;

    double rcav  = rav*cav;
    double aquu  = uurht - uulft;
    double c2ih  = 0.5*c2i;
    double ruuav = auu*rav;
    double b1 = auu*(dq1 - c2i*dq5);
    double b2 = c2ih*aupc*(dq5 + rcav*aquu);
    double b3 = c2ih*aumc*(dq5 - rcav*aquu);
    double b4 = b1 + b2 + b3;
    double b5 = cav*(b2 - b3);

    // Direction-dependent wave decomposition
    double b6, b7, b8;
    double aq1, aq2, aq3, aq4, aq5;
    if (idir == 0) {
      b6 = ruuav*(dq2 - aquu);
      b7 = ruuav*dq3;
      b8 = ruuav*dq4;
      aq1 = b4;
      aq2 = uav*b4 + b5 + b6;
      aq3 = vav*b4 + b7;
      aq4 = wav*b4 + b8;
    } else if (idir == 1) {
      b6 = ruuav*dq2;
      b7 = ruuav*(dq3 - aquu);
      b8 = ruuav*dq4;
      aq1 = b4;
      aq2 = uav*b4 + b6;
      aq3 = vav*b4 + b7 + b5;
      aq4 = wav*b4 + b8;
    } else {
      b6 = ruuav*dq2;
      b7 = ruuav*dq3;
      b8 = ruuav*(dq4 - aquu);
      aq1 = b4;
      aq2 = uav*b4 + b6;
      aq3 = vav*b4 + b7;
      aq4 = wav*b4 + b8 + b5;
    }
    aq5 = hav*b4 + (uu - r4)*b5 + uav*b6 + vav*b7 + wav*b8 - c2*b1/gm1;

    double aj = 0.5*rr;
    f[0*mdim + i] = aj*(fl[0*mdim + i] + fr[0*mdim + i1] - aq1);
    f[1*mdim + i] = aj*(fl[1*mdim + i] + fr[1*mdim + i1] - aq2);
    f[2*mdim + i] = aj*(fl[2*mdim + i] + fr[2*mdim + i1] - aq3);
    f[3*mdim + i] = aj*(fl[3*mdim + i] + fr[3*mdim + i1] - aq4);
    f[4*mdim + i] = aj*(fl[4*mdim + i] + fr[4*mdim + i1] - aq5);
  }
}

// ============================================================================
// Central inviscid RHS (inviscidRHSunified)
// Column storage: q[j + k*jmax + l*jkl + n*npts]
// ============================================================================
static void inviscidRHSunified(int nq, int nvar, double gamma,
                                const double* q, double* s, double* spec,
                                const double* timeMetric,
                                double dx, double dy, double dz,
                                int jmax, int kmax, int lmax,
                                int flux_order, int diss_order, double efac) {
  double gm1 = gamma - 1.0;
  int npts = jmax*kmax*lmax;
  int mdim = std::max({jmax, kmax, lmax});
  int qskip = npts; // column storage
  int qmult = 1;
  int tskip = npts;
  int tmult = 1;

  double* pressure = new double[npts];
  double* ft = new double[nq * mdim];
  double* qt_arr = new double[nq * mdim];
  double* f_arr = new double[nq * mdim];
  double* sigma = new double[mdim];

  int nf;
  double fdiv, ediv, eps_diss;
  if (flux_order == 2) { fdiv = 0.5; nf = 1; }
  else if (flux_order == 4) { fdiv = 1.0/12.0; nf = 2; }
  else { fdiv = 1.0/60.0; nf = 3; }

  if (diss_order == 4) { ediv = 1.0/12.0; nf = std::max(2, nf); }
  else { ediv = 1.0/60.0; nf = std::max(3, nf); }
  eps_diss = ediv * efac;

  // Compute pressure and speed of sound, zero residual
  for (int iq = 0; iq < npts; iq++) {
    double qcons[5];
    int iloc = iq*qmult;
    for (int n = 0; n < nvar; n++) {
      qcons[n] = q[iloc];
      s[iloc] = 0.0;
      iloc += qskip;
    }
    double ruu = qcons[3]*qcons[3] + qcons[2]*qcons[2] + qcons[1]*qcons[1];
    pressure[iq] = gm1*(qcons[4] - 0.5*ruu/qcons[0]);
    spec[iq] = sqrt(gamma*pressure[iq]/qcons[0]);
  }

  int jkmax = jmax*kmax;
  double ds[3] = {dx, dy, dz};
  int stride[3] = {1, jmax, jkmax};
  int ldim_arr[3] = {jkmax, jkmax, jmax};
  int kdim_arr[3] = {jmax, 1, 1};
  int dim0[3] = {jmax, kmax, lmax};

  int idim[2][3];
  for (int d = 0; d < 3; d++) {
    idim[0][d] = nf;         // 0-based start
    idim[1][d] = dim0[d]-1-nf; // 0-based end
  }

  for (int idir = 0; idir < 3; idir++) {
    int ip, ipp;
    if (idir == 1) { ipp = (idir+1)%3; ip = (idir+2)%3; }
    else           { ip = (idir+1)%3; ipp = (idir+2)%3; }

    double faceArea = ds[ip]*ds[ipp];
    int js = idim[0][idir], je = idim[1][idir];
    int ks = idim[0][ip],   ke = idim[1][ip];
    int ls = idim[0][ipp],  le = idim[1][ipp];
    int jstride = stride[idir];
    int dim2 = ldim_arr[idir];
    int dim1 = kdim_arr[idir];

    for (int l = ls; l <= le; l++) {
      for (int k = ks; k <= ke; k++) {
        int iq = l*dim2 + k*dim1;

        // Collect flux and conservative state along line
        for (int j = 0; j < dim0[idir]; j++) {
          int iloc_base = iq*qmult;
          double qcons[5];
          int iloc = iloc_base;
          for (int n = 0; n < nvar; n++) {
            qcons[n] = q[iloc];
            iloc += qskip;
          }

          double vel = qcons[idir+1]/qcons[0];
          double faceSpeed = timeMetric[idir*tskip + iq*tmult];
          double rvel = vel - faceSpeed;
          double flux[5];
          flux[0] = rvel*qcons[0];
          flux[1] = rvel*qcons[1];
          flux[2] = rvel*qcons[2];
          flux[3] = rvel*qcons[3];
          flux[4] = rvel*qcons[4] + pressure[iq]*vel;
          flux[idir+1] += pressure[iq];

          for (int n = 0; n < nvar; n++) {
            ft[n*mdim + j] = flux[n];
            qt_arr[n*mdim + j] = qcons[n];
          }
          sigma[j] = spec[iq] + fabs(vel);
          iq += jstride;
        }

        // Compute numerical fluxes at faces
        for (int j = js-1; j <= je; j++) {
          double sflux[5], dflux[5];
          if (flux_order == 2) {
            for (int n = 0; n < nvar; n++)
              sflux[n] = (ft[n*mdim+j] + ft[n*mdim+j+1])*fdiv;
          } else if (flux_order == 4) {
            for (int n = 0; n < nvar; n++)
              sflux[n] = fdiv*(-ft[n*mdim+j-1] + 7.0*(ft[n*mdim+j+1]+ft[n*mdim+j]) - ft[n*mdim+j+2]);
          } else {
            for (int n = 0; n < nvar; n++)
              sflux[n] = fdiv*(ft[n*mdim+j-2] - 8.0*(ft[n*mdim+j-1]+ft[n*mdim+j+2])
                         + 37.0*(ft[n*mdim+j]+ft[n*mdim+j+1]) + ft[n*mdim+j+3]);
          }

          double sig = sigma[j] + sigma[j+1];
          if (diss_order == 4) {
            for (int n = 0; n < nvar; n++)
              dflux[n] = eps_diss*sig*(qt_arr[n*mdim+j-1]
                         - 3.0*(qt_arr[n*mdim+j] - qt_arr[n*mdim+j+1]) - qt_arr[n*mdim+j+2]);
          } else {
            for (int n = 0; n < nvar; n++)
              dflux[n] = eps_diss*sig*(-qt_arr[n*mdim+j-2] + qt_arr[n*mdim+j+3]
                         + 5.0*(qt_arr[n*mdim+j-1] - qt_arr[n*mdim+j+2])
                         - 10.0*(qt_arr[n*mdim+j] - qt_arr[n*mdim+j+1]));
          }

          for (int n = 0; n < nvar; n++)
            f_arr[n*mdim + j] = sflux[n] - dflux[n];
        }

        // Accumulate residual
        iq = l*dim2 + k*dim1 + js*jstride;
        for (int j = js; j <= je; j++) {
          int iloc = iq*qmult;
          for (int n = 0; n < nvar; n++) {
            s[iloc] -= faceArea*(f_arr[n*mdim+j] - f_arr[n*mdim+j-1]);
            iloc += qskip;
          }
          iq += jstride;
        }
      }
    }
  }

  delete[] pressure;
  delete[] ft;
  delete[] qt_arr;
  delete[] f_arr;
  delete[] sigma;
}

// ============================================================================
// Upwind inviscid RHS with MUSCL or WENO5 + Roe solver
// Column storage only (matching Fortran)
// ============================================================================
static void inviscidRHS_upwind(int nq, int nvar, double gamma,
                                const double* q, double* s, double* spec,
                                const double* tm,
                                double dx, double dy, double dz,
                                int jmax, int kmax, int lmax,
                                const char* reconstruction) {
  double gm1 = gamma - 1.0;
  int npts = jmax*kmax*lmax;
  int mdim = std::max({jmax, kmax, lmax});
  int nf = 2;

  double* pressure = new double[npts];
  double* f_arr = new double[nvar * mdim];
  double* ft    = new double[nvar * mdim];
  double* qt_arr = new double[nvar * mdim];
  double* ql    = new double[nvar * mdim];
  double* qr    = new double[nvar * mdim];
  double* fl    = new double[nvar * mdim];
  double* fr    = new double[nvar * mdim];
  double* fspd  = new double[mdim];
  double* sigma = new double[mdim];

  double th = 1.0/3.0, qtx = 0.25, epsq = 1e-4, epsf = 1e-3;
  int ibmin = -2, ibmax = -2;

  int js = nf, je = jmax-1-nf;
  int ks = nf, ke = kmax-1-nf;
  int ls = nf, le = lmax-1-nf;

  // Pressure and speed of sound
  for (int l = 0; l < lmax; l++)
    for (int k = 0; k < kmax; k++)
      for (int j = 0; j < jmax; j++) {
        int idx = j + k*jmax + l*jmax*kmax;
        double qcons[5];
        for (int n = 0; n < nvar; n++) {
          qcons[n] = q[idx + n*npts];
          s[idx + n*npts] = 0.0;
        }
        double ruu = qcons[1]*qcons[1] + qcons[2]*qcons[2] + qcons[3]*qcons[3];
        pressure[idx] = gm1*(qcons[4] - 0.5*ruu/qcons[0]);
        spec[idx] = sqrt(gamma*pressure[idx]/qcons[0]);
      }

  bool use_weno = (strcmp(reconstruction, "weno5") == 0);

  // Direction 1 (j-sweep)
  {
    double faceArea = dy*dz;
    int idir = 0;
    for (int l = ls; l <= le; l++)
      for (int k = ks; k <= ke; k++) {
        for (int j = 0; j < jmax; j++) {
          int idx = j + k*jmax + l*jmax*kmax;
          double qcons[5];
          for (int n = 0; n < nvar; n++) qcons[n] = q[idx + n*npts];

          double vel = qcons[1]/qcons[0];
          double rvel = vel - tm[idx + 0*npts];
          double flux[5];
          flux[0] = rvel*qcons[0];
          flux[1] = rvel*qcons[1] + pressure[idx];
          flux[2] = rvel*qcons[2];
          flux[3] = rvel*qcons[3];
          flux[4] = rvel*qcons[4] + pressure[idx]*vel;

          for (int n = 0; n < nvar; n++) ft[n*mdim + j] = flux[n];
          double rhoinv = 1.0/qcons[0];
          qt_arr[0*mdim + j] = qcons[0];
          qt_arr[1*mdim + j] = qcons[1]*rhoinv;
          qt_arr[2*mdim + j] = qcons[2]*rhoinv;
          qt_arr[3*mdim + j] = qcons[3]*rhoinv;
          qt_arr[4*mdim + j] = pressure[idx];
          fspd[j] = tm[idx + 0*npts];
          sigma[j] = spec[idx] + fabs(vel);
        }

        if (use_weno) {
          fweno(qt_arr, ql, qr, 0, jmax-1, th, qtx, epsq, ibmin, ibmax, mdim, nvar);
          fweno(ft, fl, fr, 0, jmax-1, th, qtx, epsf, ibmin, ibmax, mdim, nvar);
        } else {
          muscld(qt_arr, ql, qr, 0, jmax-1, th, qtx, epsq, ibmin, ibmax, mdim, nvar);
          muscld(ft, fl, fr, 0, jmax-1, th, qtx, epsf, ibmin, ibmax, mdim, nvar);
        }

        roeflxCart(gamma, f_arr, fl, fr, ql, qr, idir, faceArea, fspd, sigma, js-1, je, mdim);

        for (int j = js; j <= je; j++) {
          int idx = j + k*jmax + l*jmax*kmax;
          for (int n = 0; n < nvar; n++)
            s[idx + n*npts] -= (f_arr[n*mdim+j] - f_arr[n*mdim+j-1]);
          spec[idx] = sigma[j];
        }
      }
  }

  // Direction 2 (k-sweep)
  {
    double faceArea = dz*dx;
    int idir = 1;
    for (int l = ls; l <= le; l++)
      for (int j = js; j <= je; j++) {
        for (int k = 0; k < kmax; k++) {
          int idx = j + k*jmax + l*jmax*kmax;
          double qcons[5];
          for (int n = 0; n < nvar; n++) qcons[n] = q[idx + n*npts];

          double vel = qcons[2]/qcons[0];
          double rvel = vel - tm[idx + 1*npts];
          double flux[5];
          flux[0] = rvel*qcons[0];
          flux[1] = rvel*qcons[1];
          flux[2] = rvel*qcons[2] + pressure[idx];
          flux[3] = rvel*qcons[3];
          flux[4] = rvel*qcons[4] + pressure[idx]*vel;

          for (int n = 0; n < nvar; n++) ft[n*mdim + k] = flux[n];
          double rhoinv = 1.0/qcons[0];
          qt_arr[0*mdim + k] = qcons[0];
          qt_arr[1*mdim + k] = qcons[1]*rhoinv;
          qt_arr[2*mdim + k] = qcons[2]*rhoinv;
          qt_arr[3*mdim + k] = qcons[3]*rhoinv;
          qt_arr[4*mdim + k] = pressure[idx];
          fspd[k] = tm[idx + 1*npts];
          sigma[k] = spec[idx] + fabs(vel);
        }

        if (use_weno) {
          fweno(qt_arr, ql, qr, 0, kmax-1, th, qtx, epsq, ibmin, ibmax, mdim, nvar);
          fweno(ft, fl, fr, 0, kmax-1, th, qtx, epsf, ibmin, ibmax, mdim, nvar);
        } else {
          muscld(qt_arr, ql, qr, 0, kmax-1, th, qtx, epsq, ibmin, ibmax, mdim, nvar);
          muscld(ft, fl, fr, 0, kmax-1, th, qtx, epsf, ibmin, ibmax, mdim, nvar);
        }

        roeflxCart(gamma, f_arr, fl, fr, ql, qr, idir, faceArea, fspd, sigma, ks-1, ke, mdim);

        for (int k = ks; k <= ke; k++) {
          int idx = j + k*jmax + l*jmax*kmax;
          for (int n = 0; n < nvar; n++)
            s[idx + n*npts] -= (f_arr[n*mdim+k] - f_arr[n*mdim+k-1]);
        }
      }
  }

  // Direction 3 (l-sweep)
  {
    double faceArea = dx*dy;
    int idir = 2;
    for (int k = ks; k <= ke; k++)
      for (int j = js; j <= je; j++) {
        for (int l = 0; l < lmax; l++) {
          int idx = j + k*jmax + l*jmax*kmax;
          double qcons[5];
          for (int n = 0; n < nvar; n++) qcons[n] = q[idx + n*npts];

          double vel = qcons[3]/qcons[0];
          double rvel = vel - tm[idx + 2*npts];
          double flux[5];
          flux[0] = rvel*qcons[0];
          flux[1] = rvel*qcons[1];
          flux[2] = rvel*qcons[2];
          flux[3] = rvel*qcons[3] + pressure[idx];
          flux[4] = rvel*qcons[4] + pressure[idx]*vel;

          for (int n = 0; n < nvar; n++) ft[n*mdim + l] = flux[n];
          double rhoinv = 1.0/qcons[0];
          qt_arr[0*mdim + l] = qcons[0];
          qt_arr[1*mdim + l] = qcons[1]*rhoinv;
          qt_arr[2*mdim + l] = qcons[2]*rhoinv;
          qt_arr[3*mdim + l] = qcons[3]*rhoinv;
          qt_arr[4*mdim + l] = pressure[idx];
          fspd[l] = tm[idx + 2*npts];
          sigma[l] = spec[idx] + fabs(vel);
        }

        if (use_weno) {
          fweno(qt_arr, ql, qr, 0, lmax-1, th, qtx, epsq, ibmin, ibmax, mdim, nvar);
          fweno(ft, fl, fr, 0, lmax-1, th, qtx, epsf, ibmin, ibmax, mdim, nvar);
        } else {
          muscld(qt_arr, ql, qr, 0, lmax-1, th, qtx, epsq, ibmin, ibmax, mdim, nvar);
          muscld(ft, fl, fr, 0, lmax-1, th, qtx, epsf, ibmin, ibmax, mdim, nvar);
        }

        roeflxCart(gamma, f_arr, fl, fr, ql, qr, idir, faceArea, fspd, sigma, ls-1, le, mdim);

        for (int l = ls; l <= le; l++) {
          int idx = j + k*jmax + l*jmax*kmax;
          for (int n = 0; n < nvar; n++)
            s[idx + n*npts] -= (f_arr[n*mdim+l] - f_arr[n*mdim+l-1]);
        }
      }
  }

  delete[] pressure;
  delete[] f_arr;
  delete[] ft;
  delete[] qt_arr;
  delete[] ql;
  delete[] qr;
  delete[] fl;
  delete[] fr;
  delete[] fspd;
  delete[] sigma;
}

// ============================================================================
// Velocity gradient computation
// Column storage: q has been converted to primitives (rho,u,v,w,T)
// qwork[iq*9 + offset]: 9 gradient components per grid point
// ============================================================================
static void velocityGradient(double dx, double dy, double dz,
                              int jmax, int kmax, int lmax, int nq,
                              const double* q, double* qwork, int order) {
  int npts = jmax*kmax*lmax;
  int qskip = npts;
  int qmult = 1;
  int mdim = std::max({jmax, kmax, lmax});

  int nf;
  // Stencil coefficients
  int nfm2; // = 2*nf+1 (stencil width)

  // Use dynamically allocated 2D arrays
  double* scof = nullptr;
  double* cof  = nullptr;
  int scof_w; // width of stencil

  if (order == 4) {
    nf = 2; scof_w = 5;
    scof = new double[25];
    cof  = new double[25];
    // scof[m + stencil*scof_w], stencil=0..4
    double s0[] = {-25, 48, -36, 16, -3};
    double s1[] = {-3, -10, 18, -6, 1};
    double s2[] = {1, -8, 0, 8, -1};
    double s3[] = {-1, 6, -18, 10, 3};
    double s4[] = {3, -16, 36, -48, 25};
    for (int i = 0; i < 5; i++) {
      scof[i + 0*5] = s0[i]/12.0;
      scof[i + 1*5] = s1[i]/12.0;
      scof[i + 2*5] = s2[i]/12.0;
      scof[i + 3*5] = s3[i]/12.0;
      scof[i + 4*5] = s4[i]/12.0;
    }
  } else if (order == 6) {
    nf = 3; scof_w = 7;
    scof = new double[49];
    cof  = new double[49];
    double s0[] = {-147, 360, -450, 400, -225, 72, -10};
    double s1[] = {-10, -77, 150, -100, 50, -15, 2};
    double s2[] = {2, -24, -35, 80, -30, 8, -1};
    double s3[] = {-1, 9, -45, 0, 45, -9, 1};
    double s4[] = {1, -8, 30, -80, 35, 24, -2};
    double s5[] = {-2, 15, -50, 100, -150, 77, 10};
    double s6[] = {10, -72, 225, -400, 450, -360, 147};
    for (int i = 0; i < 7; i++) {
      scof[i + 0*7] = s0[i]/60.0;
      scof[i + 1*7] = s1[i]/60.0;
      scof[i + 2*7] = s2[i]/60.0;
      scof[i + 3*7] = s3[i]/60.0;
      scof[i + 4*7] = s4[i]/60.0;
      scof[i + 5*7] = s5[i]/60.0;
      scof[i + 6*7] = s6[i]/60.0;
    }
  } else {
    nf = 1; scof_w = 3;
    scof = new double[9];
    cof  = new double[9];
    double s0[] = {-3, 4, -1};
    double s1[] = {-1, 0, 1};
    double s2[] = {1, -4, 3};
    for (int i = 0; i < 3; i++) {
      scof[i + 0*3] = s0[i]*0.5;
      scof[i + 1*3] = s1[i]*0.5;
      scof[i + 2*3] = s2[i]*0.5;
    }
  }

  nfm2 = 2*nf + 1;
  int nfp1 = nf + 1; // 1-based middle index in Fortran -> nf in 0-based
  double* qv = new double[3 * mdim];

  int jkmax = jmax*kmax;
  double ds[3] = {dx, dy, dz};
  int stride[3] = {1, jmax, jkmax};
  int ldim_a[3] = {jkmax, jkmax, jmax};
  int kdim_a[3] = {jmax, 1, 1};
  int dim0[3] = {jmax, kmax, lmax};

  for (int idir = 0; idir < 3; idir++) {
    int ip, ipp;
    if (idir == 1) { ipp = (idir+1)%3; ip = (idir+2)%3; }
    else           { ip = (idir+1)%3; ipp = (idir+2)%3; }

    int js_g = 0, je_g = dim0[idir]-1;
    int ks_g = 0, ke_g = dim0[ip]-1;
    int ls_g = 0, le_g = dim0[ipp]-1;

    int jstride = stride[idir];
    int iqoffset = idir*3;
    int dim2 = ldim_a[idir];
    int dim1 = kdim_a[idir];
    double dsinv = 1.0/ds[idir];

    // cof = scof * dsinv
    for (int i = 0; i < scof_w*scof_w; i++) cof[i] = scof[i]*dsinv;

    for (int l = ls_g; l <= le_g; l++) {
      for (int k = ks_g; k <= ke_g; k++) {
        int iq = l*dim2 + k*dim1;

        // Collect velocity along line
        for (int j = js_g; j <= je_g; j++) {
          int iloc = iq*qmult + qskip; // skip density
          for (int n = 0; n < 3; n++) {
            qv[n*mdim + j] = q[iloc];
            iloc += qskip;
          }
          iq += jstride;
        }

        iq = l*dim2 + k*dim1;

        // Start boundary stencils
        int iscount = 0;
        for (int j = js_g; j <= js_g+nf-1; j++) {
          double dqds[3] = {0,0,0};
          for (int m = 0; m < nfm2; m++)
            for (int n = 0; n < 3; n++)
              dqds[n] += cof[m + iscount*scof_w] * qv[n*mdim + m];
          int ilocw = iq*9 + iqoffset;
          qwork[ilocw+0] = dqds[0];
          qwork[ilocw+1] = dqds[1];
          qwork[ilocw+2] = dqds[2];
          iscount++;
          iq += jstride;
        }

        // Interior centered stencils
        // In Fortran, iscount stays at nfp1 (which is nf+1, 1-based)
        // In 0-based, the centered stencil is at index nf
        for (int j = js_g+nf; j <= je_g-nf; j++) {
          double dqds[3] = {0,0,0};
          for (int m = 1; m <= nf; m++)
            for (int n = 0; n < 3; n++) {
              // cof[nfp1-m, iscount] and cof[nfp1+m, iscount] in 1-based
              // = cof[nf-m, nf] and cof[nf+m, nf] in 0-based
              dqds[n] += cof[(nf-m) + nf*scof_w] * qv[n*mdim + j-m]
                       + cof[(nf+m) + nf*scof_w] * qv[n*mdim + j+m];
            }
          int ilocw = iq*9 + iqoffset;
          qwork[ilocw+0] = dqds[0];
          qwork[ilocw+1] = dqds[1];
          qwork[ilocw+2] = dqds[2];
          iq += jstride;
        }

        // End boundary stencils
        iscount++; // skip centered (already incremented past nf entries + the centered one is implicit)
        // In Fortran: iscount=iscount+1 after the start boundary loop, then used in end loop
        // The end boundary stencils use the last nf rows of the scof matrix
        for (int j = je_g-nf+1; j <= je_g; j++) {
          double dqds[3] = {0,0,0};
          for (int m = 0; m < nfm2; m++)
            for (int n = 0; n < 3; n++)
              dqds[n] += cof[m + iscount*scof_w] * qv[n*mdim + je_g-nfm2+1+m];
          int ilocw = iq*9 + iqoffset;
          qwork[ilocw+0] = dqds[0];
          qwork[ilocw+1] = dqds[1];
          qwork[ilocw+2] = dqds[2];
          iscount++;
          iq += jstride;
        }
      }
    }
  }

  delete[] scof;
  delete[] cof;
  delete[] qv;
}

// ============================================================================
// Convert conservative to primitive (in-place, column storage)
// ============================================================================
static void convertVariables_host(double gamma, int nq, int jmax, int kmax, int lmax,
                                   double* q, int imode) {
  int npts = jmax*kmax*lmax;
  double ggm1 = gamma*(gamma-1.0);
  double ggm1i = 1.0/ggm1;

  if (imode == 0) {
    // Conservative -> primitive
    for (int iq = 0; iq < npts; iq++) {
      double rho = q[iq];
      double rinv = 1.0/rho;
      double u = q[iq + npts]*rinv;
      double v = q[iq + 2*npts]*rinv;
      double w = q[iq + 3*npts]*rinv;
      double usq = u*u + v*v + w*w;
      double T = ggm1*(q[iq + 4*npts]*rinv - 0.5*usq);
      q[iq + npts]   = u;
      q[iq + 2*npts] = v;
      q[iq + 3*npts] = w;
      q[iq + 4*npts] = T;
    }
  } else {
    // Primitive -> conservative
    for (int iq = 0; iq < npts; iq++) {
      double rho = q[iq];
      double u = q[iq + npts];
      double v = q[iq + 2*npts];
      double w = q[iq + 3*npts];
      double T = q[iq + 4*npts];
      double usq = u*u + v*v + w*w;
      q[iq + npts]   = u*rho;
      q[iq + 2*npts] = v*rho;
      q[iq + 3*npts] = w*rho;
      q[iq + 4*npts] = T*rho*ggm1i + 0.5*usq*rho;
    }
  }
}

// ============================================================================
// Viscous RHS
// ============================================================================
static void viscousRHS(double rey, double pr, double prtr,
                        int nq, int nvar, double gamma,
                        double* q, double* qwork, double* s,
                        double dx, double dy, double dz,
                        int jmax, int kmax, int lmax,
                        int flux_order) {
  double gm1 = gamma - 1.0;
  double prfac = 1.0/(gm1*pr);
  double prtrfac = 1.0/(gm1*prtr);
  double reyinv = 1.0/rey;
  double TWOTHIRD = 2.0/3.0;
  double turmu = 0.0;
  double c2b = 0.3678;
  int npts = jmax*kmax*lmax;
  int qskip = npts;
  int qmult = 1;
  int mdim = std::max({jmax, kmax, lmax});

  int nf;
  double* dcof;
  double* icof;
  if (flux_order == 2) {
    nf = 1;
    dcof = new double[2]{-1.0, 1.0};
    icof = new double[2]{0.5, 0.5};
  } else if (flux_order == 4) {
    nf = 2;
    dcof = new double[4]{1.0/24, -27.0/24, 27.0/24, -1.0/24};
    icof = new double[4]{-1.0/16, 9.0/16, 9.0/16, -1.0/16};
  } else {
    nf = 3;
    dcof = new double[6]{-9.0/1920, 125.0/1920, -2250.0/1920, 2250.0/1920, -125.0/1920, 9.0/1920};
    icof = new double[6]{3.0/256, -25.0/256, 75.0/256, 75.0/256, -25.0/256, 3.0/256};
  }
  int nf2 = 2*nf;

  // Save a copy of q since we modify it for primitive conversion
  double* qtemp = new double[nq*npts];
  memcpy(qtemp, q, nq*npts*sizeof(double));

  // Convert to primitive
  convertVariables_host(gamma, nq, jmax, kmax, lmax, q, 0);

  // Compute velocity gradients
  velocityGradient(dx, dy, dz, jmax, kmax, lmax, nq, q, qwork, flux_order);

  int jkmax = jmax*kmax;
  double ds[3] = {dx, dy, dz};
  int stride[3] = {1, jmax, jkmax};
  int ldim_a[3] = {jkmax, jkmax, jmax};
  int kdim_a[3] = {jmax, 1, 1};
  int dim0[3] = {jmax, kmax, lmax};

  double* ft = new double[4 * mdim];
  double* qv = new double[11 * mdim];
  double* cof_dir = new double[nf2];

  for (int idir = 0; idir < 3; idir++) {
    int id1 = (idir+1)%3;
    int id2 = (idir+2)%3;
    int ip, ipp;
    if (idir == 1) { ipp = id1; ip = id2; }
    else           { ip = id1; ipp = id2; }

    double faceArea = ds[ip]*ds[ipp]*reyinv;
    double dsinv = 1.0/ds[idir];
    for (int i = 0; i < nf2; i++) cof_dir[i] = dcof[i]*dsinv;

    // 0-based range: inner region excluding 2*nf boundary layers
    int js = nf2-1;         // Fortran: nf2
    int je = dim0[idir]-nf2; // Fortran: dim0-nf2+1
    int ks, ke, ls, le;
    // For cross directions use same bounds
    ks = nf2-1; ke = dim0[ip]-nf2;
    ls = nf2-1; le = dim0[ipp]-nf2;

    int jstride = stride[idir];
    int dim2 = ldim_a[idir];
    int dim1 = kdim_a[idir];
    // iqoffset maps idir to the starting index in qwork's 9-component block
    // For idir=0 (x-sweep): skip x-grads(0,1,2), read y-grads(3,4,5)+z-grads(6,7,8) -> offset=3
    // For idir=1 (y-sweep): skip y-grads(3,4,5), read z-grads(6,7,8)+x-grads(0,1,2) -> offset=6
    // For idir=2 (z-sweep): skip z-grads(6,7,8), read x-grads(0,1,2)+y-grads(3,4,5) -> offset=0
    int iqoffset = 3*((idir+1)%3);

    for (int l = ls; l <= le; l++) {
      for (int k = ks; k <= ke; k++) {
        int iq = l*dim2 + k*dim1;

        // Collect primitive vars and cross-dir gradients
        for (int j = 0; j < dim0[idir]; j++) {
          int iloc = iq*qmult + qskip; // skip density
          for (int n = 0; n < 4; n++) { // u,v,w,T
            qv[n*mdim + j] = q[iloc];
            iloc += qskip;
          }
          // Temperature is stored as qv[4] but we also need it in slot 4
          // qv(5,j) = q(iloc) for T - already got it as n=3 (0-based = index 4)
          // Actually qv has 11 slots: 0-3 = u,v,w,T; then 5-10 = cross gradients
          // In Fortran: qv(1:4)=u,v,w,T; qv(6:11)=cross gradients
          // But we use qv(5,j) for T interpolation too - let's store it
          qv[4*mdim + j] = qv[3*mdim + j]; // T again at index 4 for interpolation

          int ilocw = iq*9;
          int m_idx = iqoffset;
          for (int n = 5; n <= 10; n++) {
            qv[n*mdim + j] = qwork[ilocw + m_idx];
            m_idx = (m_idx + 1) % 9;
          }
          iq += jstride;
        }

        iq = l*dim2 + k*dim1 + (js-nf)*jstride;

        // Compute viscous face fluxes
        for (int j = js-nf; j <= je+nf-1; j++) {
          double qprim[5] = {0,0,0,0,0};
          double gradu[4][3]; // gradu[var][dir]
          memset(gradu, 0, sizeof(gradu));
          // Fortran: jj=j-nf, m=1..nf2, index=jj+m (1-based)
          // C++: jj=j-nf+1, m=0..nf2-1, index=jj+m (0-based, same range)
          int jj = j - nf + 1;
          for (int m = 0; m < nf2; m++) {
            for (int n = 0; n < 4; n++)
              gradu[n][idir] += cof_dir[m]*qv[n*mdim + jj+m]; // derivative
            for (int n = 0; n < 5; n++)
              qprim[n] += icof[m]*qv[n*mdim + jj+m]; // interpolation
            for (int n = 0; n < 3; n++) {
              gradu[n][id1] += icof[m]*qv[(5+n)*mdim + jj+m]; // cross-dir 1
              gradu[n][id2] += icof[m]*qv[(8+n)*mdim + jj+m]; // cross-dir 2
            }
          }

          double T = qprim[3]; // Temperature
          double mu = (c2b+1.0)*T*sqrt(fabs(T))/(c2b+T);
          double visfac = mu + turmu;
          double kcond = mu*prfac + turmu*prtrfac;

          for (int p = 0; p < 3; p++)
            ft[p*mdim + j] = visfac*(gradu[p][idir] + gradu[idir][p]);
          ft[idir*mdim + j] -= TWOTHIRD*visfac*(gradu[0][0] + gradu[1][1] + gradu[2][2]);
          ft[3*mdim + j] = (ft[0*mdim+j]*qprim[0] + ft[1*mdim+j]*qprim[1] + ft[2*mdim+j]*qprim[2])
                         + kcond*gradu[3][idir];

          iq += jstride;
        }

        // Accumulate viscous residual
        iq = l*dim2 + k*dim1 + js*jstride;
        for (int j = js; j <= je; j++) {
          int iloc = iq*qmult + qskip; // skip continuity
          double visflux[4] = {0,0,0,0};
          for (int m = 0; m < nf2; m++)
            for (int n = 0; n < 4; n++)
              visflux[n] += dcof[m]*ft[n*mdim + j-nf+m];
          // Note: Fortran uses dcof (without dsinv scaling) for the second derivative
          // Wait - looking at Fortran line 230: visflux=visflux+dcof(m)*ft(:,j-nf+m-1)
          // The Fortran indexing: j-nf+m-1 where m goes 1..nf2
          // In 0-based: j-nf+(m) where m goes 0..nf2-1 -> j-nf+m
          // But the dcof used here is the original dcof (not scaled by dsinv)
          // That's correct because ft already has dsinv baked into the gradient part

          for (int n = 0; n < 4; n++) {
            s[iloc] += faceArea*visflux[n];
            iloc += qskip;
          }
          iq += jstride;
        }
      }
    }
  }

  // Restore q to conservative
  memcpy(q, qtemp, nq*npts*sizeof(double));

  delete[] qtemp;
  delete[] ft;
  delete[] qv;
  delete[] cof_dir;
  delete[] dcof;
  delete[] icof;
}
