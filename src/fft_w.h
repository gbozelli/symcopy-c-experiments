#ifndef FFT_w_H
#define FFT_w_H

#include "signal.h"
#include "fft.h"

Spectrum fast_fourier_transform(Signal signal);
Signal   inverse_fast_fourier_transform(Spectrum spectrum);

#endif
