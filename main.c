#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <time.h>
#include "fft.h"
#include "fft_w.h"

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

void inverse_fourier_transform(complex freqs[], double samples[], int n_samples) {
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
    double *even_samples = malloc(half * sizeof(double));
    double *odd_samples  = malloc(half * sizeof(double));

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
    double *even_samples = malloc(half * sizeof(double));
    double *odd_samples  = malloc(half * sizeof(double));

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

void fft_recursive(const double *x, complex *X, int n, int stride, int layers) {
    // Caso base: acabaram as camadas ou n é ímpar, faz a DFT normal
    if (layers == 0 || n % 2 != 0) {
        for (int k = 0; k < n; k++) {
            X[k] = 0;
            for (int j = 0; j < n; j++)
                X[k] += x[j * stride] * cexp(-jota * 2.0 * pi * k * j / n);
        }
        return;
    }

    int half = n / 2;

    // Pares na primeira metade de X, ímpares na segunda
    fft_recursive(x,          X,        half, 2 * stride, layers - 1);
    fft_recursive(x + stride, X + half, half, 2 * stride, layers - 1);

    // Junta as duas metades
    for (int k = 0; k < half; k++) {
        complex even = X[k];
        complex odd  = cexp(-jota * 2.0 * pi * k / n) * X[k + half];
        X[k]        = even + odd;
        X[k + half] = even - odd;
    }
}

void n_layers_FFT(Signal *signal, complex freqs[], int layers) {
    fft_recursive(signal->samples, freqs, signal->n_samples, 1, layers);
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
  #define N_SAMPLES 16384
  #define t0 0
  #define step 0.01
  #define factor 2

  double samples[N_SAMPLES] = { 0 };
  double samplesf[N_SAMPLES] = { 0 };
  complex freqs[N_SAMPLES] = { 0 };
  
  Time* time = Time_new(t0, step);

  Signal* signal = Signal_new(N_SAMPLES, samples, *time);

  senoid(signal);
  // printf("\na=");
  // print_signal(signal);

  clock_t start = clock();
  fourier_transform(signal, freqs);
  clock_t end = clock();

  printf("%f ms\n", (end - start)* 1000.0 / CLOCKS_PER_SEC);
  
  complex* K = create_DFT_matrix(N_SAMPLES);
  start = clock();
  matrix_DFT(signal, freqs, K);
  end = clock();

  printf("%f ms\n", (end - start)* 1000.0 / CLOCKS_PER_SEC);

  complex* K_half = create_DFT_matrix(N_SAMPLES / 2);

  start = clock();
  one_layer_FFT_K(signal, freqs, K_half);
  end = clock();

  printf("%f ms\n", (double)(end - start) * 1000.0 / CLOCKS_PER_SEC);

  start = clock();
  n_layers_FFT(signal, freqs, 14);
  end = clock();

  printf("%f ms\n", (double)(end - start) * 1000.0 / CLOCKS_PER_SEC);


  start = clock();

  double *temp_samples = malloc(signal->n_samples * sizeof(double));
  for (size_t i = 0; i < signal->n_samples; i++) {
    temp_samples[i] = (double)signal->samples[i];
  }
  compute_fft_from_array(temp_samples, signal->n_samples);
  end = clock();

  printf("%f ms\n", (double)(end - start) * 1000.0 / CLOCKS_PER_SEC);


  //inverse_fourier_transform(freqs, samplesf, n_samples);
  //printf("\nb=");
  //print_arrayf(samplesf, n_samples);

  return 0;
}