#include "fft.h"

void fourier_transform (Signal* signal, complex freqs[]) {
  int n = signal->n_samples;
  for(int i = 0; i < n; i++)
    for(int j = 0; j < n; j++)
      freqs[i] += cexp(-jota*2.0*pi*i*j/n)*signal->samples[j];
}