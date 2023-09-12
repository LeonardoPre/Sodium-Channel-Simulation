#include <stdio.h>
#include <math.h>
#include "auto_f2c.h"
#include "ml.h"

int func (integer ndim, const double *u, const integer *icp, const double *par, integer ijac, double *f, double *dfdu, double *dfdp) {
  f[0]= (1.0/20.0)*I_app - 2.0/5.0*n*(v + 84) - 1.0/10.0*v - 0.22000000000000003*(v - 120)*((1.0/2.0)*tanh((1.0/18.0)*v + 0.066666666666666666) + 1.0/2.0) - 6;
  f[1]= (-0.040000000000000001*n + 0.02*tanh((1.0/30.0)*v - 1.0/15.0) + 0.02)*cosh((1.0/60.0)*v - 1.0/30.0);

  return 0;
}

int stpnt (integer ndim, double t, double *u, double *par) {
  par[0]= 60;
  par[10]= 0;
  u[0]= 0;
  u[1]= 0;
  return 0;
}

int icnd (integer ndim, const double *par, const integer *icp, integer nint, const double *u, const double *uold, const double *udot, const double *upold, integer ijac, double *fi, double *dint) {

  return 0;
}

int bcnd (integer ndim, const double *par, const integer *icp, integer nbc, const double *u0, const double *u1, integer ijac, double *fb, double *dbc) {

  return 0;
}

int fopt (integer ndim, const double *u, const integer *icp, const double *par, integer ijac, double *fs, double *dfdu, double *dfdp) {
  return 0;
}

int pvls (integer ndim, const double *u, double *par) {
  return 0;
}
