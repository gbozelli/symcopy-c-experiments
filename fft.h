#ifndef FFT_H
#define FFT_H

#include <complex.h>

#define pi 3.1415
#define jota I

typedef struct {
  double t0;
  double step;
} Time;

typedef struct {
  int n_samples;
  Time time;
  double samples[];
} Signal;

void fourier_transform (Signal* signal, complex freqs[]);

#endif
