#include "fft_w.h"
#include <fftw3.h>

void compute_fft_from_array(const double *input_array, int n) {
    // 1. Allocate SIMD-aligned buffers
    int out_size = (n / 2) + 1;
    double *in = fftw_alloc_real(n);
    fftw_complex *out = fftw_alloc_complex(out_size);

    // 2. Create the plan BEFORE filling `in` (FFTW_MEASURE can overwrite `in`)
    fftw_plan plan = fftw_plan_dft_r2c_1d(n, in, out, FFTW_ESTIMATE);

    // 3. Copy data from your C array into the FFTW input buffer
    for (int i = 0; i < n; i++) {
        in[i] = input_array[i];
    }

    // 4. Execute the FFT
    fftw_execute(plan);

    fftw_destroy_plan(plan);
    fftw_free(in);
    fftw_free(out);
}