#include "fft_w.h"
#include <fftw3.h>

Spectrum fast_fourier_transform(Signal signal) {
    int n = signal->n_samples;
    int out_size = (n / 2) + 1;
    double *in = fftw_alloc_real(n);
    fftw_complex *out = fftw_alloc_complex(out_size);

    fftw_plan plan = fftw_plan_dft_r2c_1d(n, in, out, FFTW_ESTIMATE);
    for (int i = 0; i < n; i++) {
        in[i] = signal->samples[i];
    }
    fftw_execute(plan);

    return out;
}

Signal inverse_fast_fourier_transform(Spectrum spectrum) {
    int n = spectrum->n_samples;
    int out_size = (n / 2) + 1;
    fftw_complex *in  = fftw_alloc_complex(out_size);
    double       *out = fftw_alloc_real(n);

    fftw_plan p = fftw_plan_dft_c2r_1d(n, in, out, FFTW_ESTIMATE);
    for (int i = 0; i < out_size; i++) {
        in[i] = spectrum->samples[i];
    }
    fftw_execute(p);

    return out;
}
