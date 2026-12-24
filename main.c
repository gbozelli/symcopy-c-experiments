#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <time.h>
#include "fft.h"

#define pi 3.1415
#define jota I

Time* Time_new (float t0, float step) { 
  Time* time = malloc(sizeof(Time));
  time->t0 = t0;
  time->step = step;
  return time;
}

Signal* Signal_new (int n_samples, float samples[], Time time) { 
  Signal* signal = malloc(sizeof(Signal) + n_samples * sizeof(float));
  signal->n_samples = n_samples;
  for(int i = 0; i < n_samples; i++)
    signal->samples[i] = samples[i];
  signal->time = time;
  return signal;
}

complex* create_DFT_matrix(int n) {
    complex* K = malloc(n * n * sizeof(complex));
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            K[i * n + j] = cexp(-jota * 2.0 * pi * i * j / n);
        }
    }
    return K;
}

void matrix_DFT(Signal* signal, complex freqs[], complex* K) {
    int n = signal->n_samples;
    for (int i = 0; i < n; i++) {
        freqs[i] = 0;
        for (int j = 0; j < n; j++) {
            freqs[i] += K[i * n + j] * signal->samples[j];
        }
    }
}

void inverse_fourier_transform(complex freqs[], float samples[], int n_samples) {
  int n = n_samples;
  for(int i = 0; i < n; i++)
    for(int j = 0; j < n; j++)
      samples[i] += cexp(-jota*2.0*pi*i*j/n)*freqs[j]/n;
}

void one_layer_FFT(Signal* signal, complex freqs[]) {
    int N = signal->n_samples;
    if (N % 2 > 0) {
        printf("Warning: length of x is not a power of two\n");
        return;
    }

    int half = N / 2;
    float *even_samples = malloc(half * sizeof(float));
    float *odd_samples  = malloc(half * sizeof(float));

    for (int i = 0; i < half; i++) {
        even_samples[i] = signal->samples[2 * i];
        odd_samples[i]  = signal->samples[2 * i + 1];
    }

    Signal* even = Signal_new(half, even_samples, signal->time);
    Signal* odd  = Signal_new(half, odd_samples, signal->time);

    complex *K_half = create_DFT_matrix(half);
    complex *X_even = malloc(half * sizeof(complex));
    complex *X_odd  = malloc(half * sizeof(complex));

    matrix_DFT(even, X_even, K_half);
    matrix_DFT(odd, X_odd, K_half);

    for (int k = 0; k < half; k++) {
        complex f1 = cexp(-jota * 2.0 * pi * k / N);
        complex f2 = cexp(-jota * 2.0 * pi * (k + half) / N);
        freqs[k]        = X_even[k] + f1 * X_odd[k];
        freqs[k + half] = X_even[k] + f2 * X_odd[k];
    }

    free(even_samples); free(odd_samples);
    free(even); free(odd);
    free(K_half); free(X_even); free(X_odd);
}

void one_layer_FFT_K(Signal* signal, complex freqs[], complex* K_half) {
    int N = signal->n_samples;
    if (N % 2 > 0) {
        printf("Warning: length of x is not a power of two\n");
        return;
    }

    int half = N / 2;
    float *even_samples = malloc(half * sizeof(float));
    float *odd_samples  = malloc(half * sizeof(float));

    for (int i = 0; i < half; i++) {
        even_samples[i] = signal->samples[2 * i];
        odd_samples[i]  = signal->samples[2 * i + 1];
    }

    Signal* even = Signal_new(half, even_samples, signal->time);
    Signal* odd  = Signal_new(half, odd_samples, signal->time);

    complex *X_even = malloc(half * sizeof(complex));
    complex *X_odd  = malloc(half * sizeof(complex));

    matrix_DFT(even, X_even, K_half);
    matrix_DFT(odd, X_odd, K_half);

    for (int k = 0; k < half; k++) {
        complex f1 = cexp(-jota * 2.0 * pi * k / N);
        complex f2 = cexp(-jota * 2.0 * pi * (k + half) / N);
        freqs[k]        = X_even[k] + f1 * X_odd[k];
        freqs[k + half] = X_even[k] + f2 * X_odd[k];
    }

    free(even_samples); free(odd_samples);
    free(even); free(odd);
    free(X_even); free(X_odd);
}


Signal* upsampling (Signal* signal, int factor) {
  #define new_n (signal->n_samples) * factor
  float arr[new_n] = {};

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

void print_arrayf(float array[], int size) {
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
  #define n_samples 4092
  #define t0 0
  #define step 0.01
  #define factor 2

  float samples[n_samples] = { 0 };
  float samplesf[n_samples] = { 0 };
  complex freqs[n_samples] = { 0 };
  
  Time* time = Time_new(t0, step);

  Signal* signal = Signal_new(n_samples, samples, *time);

  senoid(signal);
  // printf("\na=");
  // print_signal(signal);

  clock_t start = clock();
  fourier_transform(signal, freqs);
  clock_t end = clock();

  printf("%f ms\n", (end - start)* 1000.0 / CLOCKS_PER_SEC);
  
  complex* K = create_DFT_matrix(n_samples);
  start = clock();
  matrix_DFT(signal, freqs, K);
  end = clock();

  printf("%f ms\n", (end - start)* 1000.0 / CLOCKS_PER_SEC);

  start = clock();
  one_layer_FFT(signal, freqs);
  end = clock();

  printf("%f ms\n", (end - start)* 1000.0 / CLOCKS_PER_SEC);

  complex* K_half = create_DFT_matrix(n_samples / 2);

  start = clock();
  one_layer_FFT_K(signal, freqs, K_half);
  end = clock();

  printf("%f ms\n", (double)(end - start) * 1000.0 / CLOCKS_PER_SEC);

  //inverse_fourier_transform(freqs, samplesf, n_samples);
  //printf("\nb=");
  //print_arrayf(samplesf, n_samples);

  return 0;
}