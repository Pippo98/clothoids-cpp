// Minimal emulation of the C MEX API used by the MEX files, so that they can be tested without MATLAB (see
// mex_emulation_test.cpp). Arrays are real matrices (column major) of class double, logical or uint64, or char row
// vectors.
#pragma once

#include <cstddef>

struct mxArray;
using mwSize    = std::size_t;
using mxLogical = bool;
enum mxComplexity {
  mxREAL,
  mxCOMPLEX
};
enum mxClassID {
  mxUNKNOWN_CLASS,
  mxCHAR_CLASS,
  mxLOGICAL_CLASS,
  mxDOUBLE_CLASS,
  mxUINT64_CLASS
};

extern "C" {
void mexErrMsgIdAndTxt(const char *id, const char *fmt, ...);
void mexLock(void);
void mexUnlock(void);
void *mxMalloc(mwSize n);
void mxFree(void *p);
int mxGetString(const mxArray *a, char *buf, mwSize buflen);
mxClassID mxGetClassID(const mxArray *a);
bool mxIsChar(const mxArray *a);
bool mxIsDouble(const mxArray *a);
bool mxIsLogical(const mxArray *a);
bool mxIsNumeric(const mxArray *a);
bool mxIsComplex(const mxArray *a);
bool mxIsSparse(const mxArray *a);
std::size_t mxGetNumberOfElements(const mxArray *a);
std::size_t mxGetM(const mxArray *a);
std::size_t mxGetN(const mxArray *a);
double mxGetScalar(const mxArray *a);
void *mxGetData(const mxArray *a);
mxArray *mxCreateDoubleScalar(double v);
mxArray *mxCreateDoubleMatrix(mwSize m, mwSize n, mxComplexity c);
mxArray *mxCreateLogicalScalar(mxLogical v);
mxArray *mxCreateLogicalMatrix(mwSize m, mwSize n);
mxLogical *mxGetLogicals(const mxArray *a);
mxArray *mxCreateNumericMatrix(mwSize m, mwSize n, mxClassID id, mxComplexity c);
// Each MEX file is compiled with mexFunction renamed to the name of the file.
void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[]);
}
