#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <time.h>
#include "fft_w.h"

typedef struct {
  int n_samples;
  double t0;
  double sampling_freq;
  double *samples;
} Signal;

typedef struct {
  int n_samples;
  double t0;
  double sampling_freq;
  complex *samples;
} Spectrum;

Signal create_signal (int n_samples, complex samples[], double t0, double sampling_freq) { 
  Signal signal = malloc(sizeof(Signal) + n_samples * sizeof(double));
  signal->n_samples = n_samples;
  for(int i = 0; i < n_samples; i++)
    signal->samples[i] = samples[i];
  signal->t0 = t0;
  signal->sampling_freq = sampling_freq;
  return signal;
}

Spectrum create_spectrum (int n_samples, complex samples[], double t0, double sampling_freq) { 
  Spectrum spectrum = malloc(sizeof(Signal) + n_samples * sizeof(double));
  spectrum->n_samples = n_samples;
  for(int i = 0; i < n_samples; i++)
    spectrum->samples[i] = samples[i];
  spectrum->t0 = t0;
  spectrum->sampling_freq = sampling_freq;
  return spectrum;
}


