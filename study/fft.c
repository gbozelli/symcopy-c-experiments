#include <stdlib.h>
#include <math.h>
#include "fft.h"

void discrete_fourier_transform (Signal* signal, complex freqs[]) {
  int n = signal->n_samples;
  for(int i = 0; i < n; i++) {
    freqs[i] = 0;
    for(int j = 0; j < n; j++)
      freqs[i] += cexp(-jota * 2.0 * pi * i * j / n) * signal->samples[j];
  }
}

void inverse_fourier_transform(complex freqs[], double samples[], int n_samples) {
  int n = n_samples;
  for(int i = 0; i < n; i++) {
    samples[i] = 0;
    for(int j = 0; j < n; j++)
      samples[i] += creal(cexp(jota * 2.0 * pi * i * j / n) * freqs[j]) / n;
  }
}

complex* create_K_matrix(int n) {
    complex* K = malloc(n * n * sizeof(complex));
    for(int i = 0; i < n; i++) {
        for(int j = 0; j < n; j++) {
            K[i * n + j] = cexp(-jota * 2.0 * pi * i * j / n);
        }
    }
    return K;
}

void matrix_fft(Signal* signal, complex freqs[], complex* K) {
    int n = signal->n_samples;
    for (int i = 0; i < n; i++) {
        freqs[i] = 0;
        for (int j = 0; j < n; j++) {
            freqs[i] += K[i * n + j] * signal->samples[j];
        }
    }
}

void inverse_matrix_fft(complex freqs[], double samples[], int n_samples, complex* K) {
    int n = n_samples;
    for (int i = 0; i < n; i++) {
        samples[i] = 0;
        for (int j = 0; j < n; j++) {
            samples[i] += creal(conj(K[i * n + j]) * freqs[j]);
        }
        samples[i] /= n;
    }
}

void matrix_discrete_fourier_transform(Signal* signal, complex freqs[]) {
  complex* K = create_K_matrix(signal->n_samples);
  matrix_fft(signal, freqs, K);
  free(K);
}

void inverse_matrix_discrete_fourier_transform(complex freqs[], double samples[], int n_samples) {
  complex* K = create_K_matrix(n_samples);
  inverse_matrix_fft(freqs, samples, n_samples, K);
  free(K);
}

complex* create_W(int n) {
    complex* W = malloc(n * sizeof(complex));
    for(int k = 0; k < n; k++)
        W[k] = cexp(-jota * 2.0 * pi * k / n);
    return W;
}

void fft(const double *x, complex *X, const complex* W, int n, int step, int layers) {
    if (layers == 0 || n % 2 != 0) {
        for (int k = 0; k < n; k++) {
            X[k] = 0;
            for (int j = 0; j < n; j++)
                X[k] += x[j * step] * W[(k * j % n) * step];
        }
        return;
    }

    int half = n / 2;
    fft(x, X, W, half, 2 * step, layers - 1);
    fft(x + step, X + half, W, half, 2 * step, layers - 1);

    for(int k = 0; k < half; k++) {
        complex even = X[k];
        complex odd = W[k * step] * X[k + half];
        X[k] = even + odd;
        X[k + half] = even - odd;
    }
}

void inverse_fft(const complex *X, complex *x, const complex* W, int n, int step, int layers) {
    if (layers == 0 || n % 2 != 0) {
        for (int k = 0; k < n; k++) {
            x[k] = 0;
            for (int j = 0; j < n; j++)
                x[k] += X[j * step] * conj(W[(k * j % n) * step]);
        }
        return;
    }

    int half = n / 2;
    inverse_fft(X, x, W, half, 2 * step, layers - 1);
    inverse_fft(X + step, x + half, W, half, 2 * step, layers - 1);

    for(int k = 0; k < half; k++) {
        complex even = x[k];
        complex odd = conj(W[k * step]) * x[k + half];
        x[k] = even + odd;
        x[k + half] = even - odd;
    }
}

void fast_fourier_transform(Signal *signal, complex freqs[]) {
  int layers = (int)log2(signal->n_samples);
  complex* W = create_W(signal->n_samples);
  fft(signal->samples, freqs, W, signal->n_samples, 1, layers);
  free(W);
}

void inverse_fast_fourier_transform(complex freqs[], double samples[], int n_samples) {
  int layers = (int)log2(n_samples);
  complex* W = create_W(n_samples);
  complex* x = malloc(n_samples * sizeof(complex));
  inverse_fft(freqs, x, W, n_samples, 1, layers);

  for(int i = 0; i < n_samples; i++)
    samples[i] = creal(x[i]) / n_samples;

  free(x);
  free(W);
}
