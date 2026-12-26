# symcopy-c-experiments

Just some experiments for SimCOPy using C

## Running files

Powershell:

```bash
gcc yourfile.c -o yourfile
.\yourfile
```

Various files:

```
gcc -c other_file.c -o other_file.o
gcc -c yourfile.c -o yourfile.o
gcc fft.o yourfile.o -o yourfile
```

For FFTW:

```powershell
gcc -g -O0 -Wall -Wextra *.c -o programa.exe -lfftw3 -lm; if ($?) { .\programa.exe }
```

## Debug

```
gcc -g -O0 -Wall -Wextra main.c -o yourfile.exe
```

breakipoint + `F5`
`F10` -> new line
`F11` -> function 
`Shift+F11` leaves function

## Signal



## DTFT
ref: [notebook](https://github.com/ratt-ru/foi-course/blob/master/2_Mathematical_Groundwork/2_8_the_discrete_fourier_transform.ipynb)

$$
t_n = t_0 + n\Delta t \\
f_k = \frac {kf_s}{N} = \frac {k}{N\Delta t} \\
$$

Definition of DTFT:

$$
X_k(f) = \sum_{n=0}^{N-1} x[n]e^{-j2\pi nk/N} \\
$$

Inverse:

$$
x[n] = \frac{1}{N} \sum_{k=0}^{N-1} X_ke^{j2\pi nk/N} \\
$$

Euler theorem:

$$
e^{j\theta} = cos(\theta) + jsen(\theta) \\
e^{-j\theta} = cos(\theta) - jsen(\theta)
$$

Matrix DTFT