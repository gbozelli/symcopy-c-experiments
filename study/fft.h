#ifndef FFT_H
#define FFT_H

#include <complex.h>

#define pi 3.14159265358979323846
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

void discrete_fourier_transform(Signal* signal, complex freqs[]);
void inverse_fourier_transform(complex freqs[], double samples[], int n_samples);

complex* create_K_matrix(int n);
void matrix_fft(Signal* signal, complex freqs[], complex* K);
void inverse_matrix_fft(complex freqs[], double samples[], int n_samples, complex* K);
void matrix_discrete_fourier_transform(Signal* signal, complex freqs[]);
void inverse_matrix_discrete_fourier_transform(complex freqs[], double samples[], int n_samples);

complex* create_W(int n);
void fft(const double *x, complex *X, const complex* W, int n, int step, int layers);
void inverse_fft(const complex *X, complex *x, const complex* W, int n, int step, int layers);
void fast_fourier_transform(Signal *signal, complex freqs[]);
void inverse_fast_fourier_transform(complex freqs[], double samples[], int n_samples);

#endif
