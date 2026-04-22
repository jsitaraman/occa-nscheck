// Method of Manufactured Solutions (MMS) for Navier-Stokes
// Converted from navier_stokes_mms.f90
// Uses complex-step differentiation for exact divergences
#pragma once
#include <cmath>
#include <complex>

using dcomplex = std::complex<double>;

struct MMSParams {
  double gamma  = 1.4;
  double pr     = 0.72;
  double prtr   = 0.9;
  double rey    = 1000.0;
  double c2b    = 0.3678;
  double gm1, ggm1, prfac, prtrfac, reyinv, TWOTHIRD;
  double turmu  = 0.0;
  double eps    = 1e-10;

  void init() {
    gm1      = gamma - 1.0;
    ggm1     = gamma * gm1;
    prfac    = 1.0 / (gm1 * pr);
    prtrfac  = 1.0 / (gm1 * prtr);
    reyinv   = 1.0 / rey;
    TWOTHIRD = 2.0 / 3.0;
    turmu    = 0.0;
  }
};

// Real-valued MMS solution: returns conservative variables q[0..4]
inline void getqreal(double q[5], double x, double y, double z, double gamma) {
  double rho = 1.0 + 0.1 * exp(-x*x - y*y - z*z);
  double u   = 0.1 * sin(x*x + y*y + z*z);
  double v   = 0.1 * cos(x*x + y*y + z*z);
  double w   = 0.1 * sin(x*y + x*z + y*z);
  double p   = 1.0/gamma + 0.1 * sin(x) * sin(y) * sin(z);
  double e   = p/(gamma - 1.0) + 0.5 * rho * (u*u + v*v + w*w);
  q[0] = rho;
  q[1] = rho * u;
  q[2] = rho * v;
  q[3] = rho * w;
  q[4] = e;
}

// Complex-valued getq for complex-step differentiation
inline void getq_cplx(dcomplex q[5], dcomplex x, dcomplex y, dcomplex z, double gamma) {
  dcomplex rho = 1.0 + 0.1 * exp(-x*x - y*y - z*z);
  dcomplex u   = 0.1 * sin(x*x + y*y + z*z);
  dcomplex v   = 0.1 * cos(x*x + y*y + z*z);
  dcomplex w   = 0.1 * sin(x*y + x*z + y*z);
  dcomplex p   = 1.0/gamma + 0.1 * sin(x) * sin(y) * sin(z);
  dcomplex e   = p/(gamma - 1.0) + 0.5 * rho * (u*u + v*v + w*w);
  q[0] = rho;
  q[1] = rho * u;
  q[2] = rho * v;
  q[3] = rho * w;
  q[4] = e;
}

// Complex-valued velocity gradients
inline void gradq_cplx(dcomplex gradu[3][4], dcomplex x, dcomplex y, dcomplex z, double gamma) {
  dcomplex rho = 1.0 + 0.1 * exp(-x*x - y*y - z*z);
  dcomplex u   = 0.1 * sin(x*x + y*y + z*z);
  dcomplex v   = 0.1 * cos(x*x + y*y + z*z);
  dcomplex w   = 0.1 * sin(x*y + x*z + y*z);
  dcomplex p   = 1.0/gamma + 0.1 * sin(x) * sin(y) * sin(z);
  dcomplex T   = gamma * p / rho;

  dcomplex drho_dx = -2.0*x*(rho - 1.0);
  dcomplex drho_dy = -2.0*y*(rho - 1.0);
  dcomplex drho_dz = -2.0*z*(rho - 1.0);

  dcomplex dp_dx = 0.1 * cos(x) * sin(y) * sin(z);
  dcomplex dp_dy = 0.1 * sin(x) * cos(y) * sin(z);
  dcomplex dp_dz = 0.1 * sin(x) * sin(y) * cos(z);

  dcomplex du_dx = 2.0*x*v, du_dy = 2.0*y*v, du_dz = 2.0*z*v;
  dcomplex dt_dx = gamma*(dp_dx/rho - p*drho_dx/(rho*rho));

  dcomplex dv_dx = -2.0*x*u, dv_dy = -2.0*y*u, dv_dz = -2.0*z*u;
  dcomplex dt_dy = gamma*(dp_dy/rho - p*drho_dy/(rho*rho));

  dcomplex wp = 0.1 * cos(x*y + x*z + y*z);
  dcomplex dw_dx = (y+z)*wp, dw_dy = (x+z)*wp, dw_dz = (x+y)*wp;
  dcomplex dt_dz = gamma*(dp_dz/rho - p*drho_dz/(rho*rho));

  // gradu[idir][var]: idir=0->d/dx, 1->d/dy, 2->d/dz; var=0->u, 1->v, 2->w, 3->T
  gradu[0][0] = du_dx; gradu[0][1] = dv_dx; gradu[0][2] = dw_dx; gradu[0][3] = dt_dx;
  gradu[1][0] = du_dy; gradu[1][1] = dv_dy; gradu[1][2] = dw_dy; gradu[1][3] = dt_dy;
  gradu[2][0] = du_dz; gradu[2][1] = dv_dz; gradu[2][2] = dw_dz; gradu[2][3] = dt_dz;
}

// Inviscid flux in direction idir (0-based)
inline void inviscidFlux_cplx(int idir, dcomplex flux[5], dcomplex xx[3], double gamma) {
  dcomplex q[5];
  getq_cplx(q, xx[0], xx[1], xx[2], gamma);
  dcomplex p = (gamma - 1.0) * (q[4] - 0.5*(q[1]*q[1] + q[2]*q[2] + q[3]*q[3])/q[0]);
  dcomplex vel = q[idir+1] / q[0];
  flux[0] = q[0] * vel;
  flux[1] = q[1] * vel;
  flux[2] = q[2] * vel;
  flux[3] = q[3] * vel;
  flux[4] = (q[4] + p) * vel;
  flux[idir+1] += p;
}

// Viscous flux in direction idir (0-based)
inline void viscousFlux_cplx(int idir, dcomplex vflux[5], dcomplex xx[3],
                             const MMSParams& mp) {
  dcomplex q[5];
  getq_cplx(q, xx[0], xx[1], xx[2], mp.gamma);
  dcomplex gradu[3][4];
  gradq_cplx(gradu, xx[0], xx[1], xx[2], mp.gamma);

  dcomplex p = mp.gm1 * (q[4] - 0.5*(q[1]*q[1] + q[2]*q[2] + q[3]*q[3])/q[0]);
  dcomplex T = mp.gamma * p / q[0];
  dcomplex mu = (mp.c2b + 1.0) * T * sqrt(T) / (mp.c2b + T);
  dcomplex kcond = mu * mp.prfac + mp.turmu * mp.prtrfac;
  mu = mu + mp.turmu;

  vflux[0] = dcomplex(0.0, 0.0);
  // momentum: tau_{p,idir} = mu*(du_p/dx_idir + du_idir/dx_p)
  for (int p = 0; p < 3; p++)
    vflux[p+1] = mu * (gradu[p][idir] + gradu[idir][p]);
  // bulk viscosity
  vflux[idir+1] -= mp.TWOTHIRD * mu * (gradu[0][0] + gradu[1][1] + gradu[2][2]);
  // energy
  vflux[4] = (q[1]*vflux[1] + q[2]*vflux[2] + q[3]*vflux[3])/q[0]
           + kcond * gradu[idir][3];

  for (int n = 0; n < 5; n++)
    vflux[n] *= mp.reyinv;
}

// Compute exact inviscid divergence via complex-step at all grid points
// Column storage: x[j + k*jmax + l*jmax*kmax + dim*npts], same for s
inline void inviscidDivergence(const double* x, double* s, int nq,
                               int jmax, int kmax, int lmax, double gamma, double eps) {
  int npts = jmax * kmax * lmax;
  for (int i = 0; i < npts; i++) {
    dcomplex xx[3];
    xx[0] = dcomplex(x[i], 0.0);
    xx[1] = dcomplex(x[i + npts], 0.0);
    xx[2] = dcomplex(x[i + 2*npts], 0.0);

    for (int idir = 0; idir < 3; idir++) {
      dcomplex xp[3] = {xx[0], xx[1], xx[2]};
      xp[idir] += dcomplex(0.0, eps);
      dcomplex flux[5];
      inviscidFlux_cplx(idir, flux, xp, gamma);
      for (int n = 0; n < 5; n++)
        s[i + n*npts] -= flux[n].imag() / eps;
    }
  }
}

// Compute exact viscous divergence via complex-step
inline void viscousDivergence(const double* x, double* s, int nq,
                              int jmax, int kmax, int lmax, const MMSParams& mp) {
  int npts = jmax * kmax * lmax;
  for (int i = 0; i < npts; i++) {
    dcomplex xx[3];
    xx[0] = dcomplex(x[i], 0.0);
    xx[1] = dcomplex(x[i + npts], 0.0);
    xx[2] = dcomplex(x[i + 2*npts], 0.0);

    for (int idir = 0; idir < 3; idir++) {
      dcomplex xp[3] = {xx[0], xx[1], xx[2]};
      xp[idir] += dcomplex(0.0, mp.eps);
      dcomplex vflux[5];
      viscousFlux_cplx(idir, vflux, xp, mp);
      for (int n = 0; n < 5; n++)
        s[i + n*npts] += vflux[n].imag() / mp.eps;
    }
  }
}
