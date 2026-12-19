#include <stdio.h>
#include <stdlib.h>

typedef struct {
  int n_samples;
  float samples[];
} Signal;

Signal* Signal_new (int n_samples, float samples[]) { 
  Signal* signal = malloc(sizeof(Signal));
  signal->n_samples = n_samples;
  return signal;
}

// https://cp-algorithms.com/algebra/fft.html

void fourier_transform () {

}

void inverse_fourier_transform () {

}

void upsampling () {

}

void downsampling () {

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

int main() {
  int n_samples = 5;
  float samples[] = {0, 1, 2, 1, 2};

  Signal* signal = Signal_new(n_samples, samples);

  print_signal(signal);

  return 0;
}