// Minimal emulation of the C MEX API used by clothoids_mex.cpp, so that the
// gateway can be tested without MATLAB (see mex_emulation_test.cpp). Arrays
// are real double matrices (column major) or char row vectors.
#pragma once

#include <cstddef>

struct mxArray;
using mwSize = std::size_t;
enum mxComplexity {
  mxREAL,
  mxCOMPLEX
};

extern "C" {
void mexErrMsgIdAndTxt(const char *id, const char *fmt, ...);
char *mxArrayToString(const mxArray *a);
void mxFree(void *p);
bool mxIsChar(const mxArray *a);
bool mxIsDouble(const mxArray *a);
bool mxIsComplex(const mxArray *a);
std::size_t mxGetNumberOfElements(const mxArray *a);
std::size_t mxGetM(const mxArray *a);
std::size_t mxGetN(const mxArray *a);
double mxGetScalar(const mxArray *a);
double *mxGetPr(const mxArray *a);
mxArray *mxCreateString(const char *s);
mxArray *mxCreateDoubleScalar(double v);
mxArray *mxCreateDoubleMatrix(mwSize m, mwSize n, mxComplexity c);
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]);
}
