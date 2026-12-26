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

Signal create_signal (int n_samples, complex samples[], double t0, double sampling_freq); 
Spectrum create_spectrum (int n_samples, complex samples[], double t0, double sampling_freq);
