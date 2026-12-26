#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <time.h>
#include "fft.h"
#include "fft_w.h"
#include "plot.h"

#define pi 3.14159265358979323846
#define jota I

Time* Time_new (double t0, double step) { 
  Time* time = malloc(sizeof(Time));
  time->t0 = t0;
  time->step = step;
  return time;
}

Signal* Signal_new (int n_samples, double samples[], Time time) { 
  Signal* signal = malloc(sizeof(Signal) + n_samples * sizeof(double));
  signal->n_samples = n_samples;
  for(int i = 0; i < n_samples; i++)
    signal->samples[i] = samples[i];
  signal->time = time;
  return signal;
}

Signal* upsampling (Signal* signal, int factor) {
  #define new_n (signal->n_samples) * factor
  double arr[new_n] = {};

  for (int i = 0; i < new_n; i++) {
    if(i%factor)
      arr[i] = signal->samples[i%factor]; 
    else
      arr[i] = 0;
  }

  Time* new_time = Time_new(signal->time.t0, signal->time.step/factor);

  Signal* upsampled_signal = Signal_new(new_n, arr, *new_time);

  return upsampled_signal;
}

void downsampling (Signal* signal, int factor) {

}

void print_signal(Signal* signal) {
  printf("[");
  for(int i = 0; i < signal->n_samples; i++) {
    printf("%f ,", signal->samples[i]);
    if(i == signal->n_samples - 1) 
      printf("%f", signal->samples[i]);
  }
  printf("]");
}

void print_arrayc(complex array[], int size) {
  printf("[");
  for(int i = 0; i < size; i++) {
    printf("%f j%f\n", creal(array[i]), cimag(array[i]));
    if(i == size - 1) 
      printf("%f j%f\n", creal(array[i]), cimag(array[i]));
  }
  printf("]");
}

void print_arrayf(double array[], int size) {
  printf("[");
  for(int i = 0; i < size; i++) {
    printf("%f ,", array[i]);
    if(i == size - 1) 
      printf("%f", array[i]);
  }
  printf("]");
}

void senoid (Signal* signal) {
  for (int i = 0; i < signal->n_samples; i++) {
    signal->samples[i] = sin(i*pi/16);
  }
}

void print_test () {
  for (int i = 0; i < 20; i++) {
    printf("%f\n", sin(i*pi/4));
  }
}

int main() {
  #define N_SAMPLES 4096
  #define t0 0
  #define step 0.01
  #define factor 2

  double samples[N_SAMPLES] = { 0 };
  
  Time* time = Time_new(t0, step);

  Signal* signal = Signal_new(N_SAMPLES, samples, *time);

  senoid(signal);

  size_t freqs_size = N_SAMPLES * sizeof(complex);
  size_t samples_size = N_SAMPLES * sizeof(double);

  complex* dft_freqs = malloc(freqs_size);
  double* dft_samples = malloc(samples_size);
  discrete_fourier_transform(signal, dft_freqs);
  inverse_fourier_transform(dft_freqs, dft_samples, N_SAMPLES);

  complex* matrix_freqs = malloc(freqs_size);
  double* matrix_samples = malloc(samples_size);
  matrix_discrete_fourier_transform(signal, matrix_freqs);
  inverse_matrix_discrete_fourier_transform(matrix_freqs, matrix_samples, N_SAMPLES);

  complex* fft_freqs = malloc(freqs_size);
  double* fft_samples = malloc(samples_size);
  fast_fourier_transform(signal, fft_freqs);
  inverse_fast_fourier_transform(fft_freqs, fft_samples, N_SAMPLES);

  // this inverse writes in a signal, so it uses another one to keep the original
  complex* w3_freqs = malloc(freqs_size);
  Signal* w3_signal = Signal_new(N_SAMPLES, samples, *time);
  fast_fourier_transform_w3(signal, w3_freqs);
  inverse_fast_fourier_transform_w3(w3_signal, w3_freqs);

  Transform transforms[] = {
    { "DFT direta", dft_freqs, dft_samples },
    { "DFT com matriz", matrix_freqs, matrix_samples },
    { "FFT recursiva", fft_freqs, fft_samples },
    { "FFTW", w3_freqs, w3_signal->samples },
  };

  if (plot_transforms("transforms.svg", signal, transforms, 4) == 0)
    printf("plot saved in transforms.svg\n");
  else
    printf("could not save transforms.svg\n");

  free(dft_freqs); free(dft_samples);
  free(matrix_freqs); free(matrix_samples);
  free(fft_freqs); free(fft_samples);
  free(w3_freqs); free(w3_signal);
  free(signal); free(time);

  return 0;
}