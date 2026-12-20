#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define pi 3.1415

typedef struct {
  float t0;
  float step;
} Time;

typedef struct {
  int n_samples;
  Time time;
  float samples[];
} Signal;


Time* Time_new (float t0, float step) { 
  Time* time = malloc(sizeof(Time));
  time->t0 = t0;
  time->step = step;
  return time;
}

Signal* Signal_new (int n_samples, float samples[], Time time) { 
  Signal* signal = malloc(sizeof(Signal));
  signal->n_samples = n_samples;
  signal->time = time;
  return signal;
}

// https://cp-algorithms.com/algebra/fft.html

void fourier_transform (Signal* signal) {

}

void inverse_fourier_transform (Signal* signal) {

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

void senoid (Signal* signal) {
  for (int i = 0; i < signal->n_samples; i++) {
    signal->samples[i] = sin(i*pi/4);
  }
}

void print_test () {
  for (int i = 0; i < 20; i++) {
    printf("%f\n", sin(i*pi/4));
  }
}

int main() {
  #define n_samples 20
  #define t0 0
  #define step 0.01
  #define factor 2

  float samples[n_samples] = { 0 };
  
  Time* time = Time_new(t0, step);

  Signal* signal = Signal_new(n_samples, samples, *time);

  senoid(signal);

  print_signal(signal);

  Signal* upsampled_signal = upsampling(signal, factor);

  print_signal(upsampled_signal);

  return 0;
}