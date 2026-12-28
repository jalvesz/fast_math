[![DOI](https://zenodo.org/badge/681533852.svg)](https://zenodo.org/badge/latestdoi/681533852)
# Fortran Fast math
A collection of functions for fast number crunching using Fortran.

In order to get the maximum performance of this library, compile with "-O3 -march=native -flto" (or equivalent). Note: For the elemental functions, inlinement is key to extract maximum performance. It can be achieved either by use of the `-flto`(gcc)/`-ipo`(intel) flag or using the `include` mechanism.

# Building and testing with fpm

The compiler-specific profiles require fpm 0.14.0 or later. Select the profile
matching the compiler and operating system, for example:

```shell
fpm test --compiler gfortran --profile gfortran-linux
fpm test --compiler ifx --profile ifx-windows
fpm test --compiler flang --profile flang-macos
fpm test --compiler lfortran --profile lfortran-linux
fpm test --compiler nvfortran --profile nvfortran-ng-linux
```

Profiles are available for gfortran, flang, and lfortran on Linux, macOS, and Windows;
ifx and ifort on Linux and Windows; and nvfortran-ng on Linux. Use the profile
name `<compiler>-<os>`, with `macos` for macOS. The ifort profiles replace
the former `ltestifort` and `wtestifort` response-file commands. CI uses fpm
0.14.0, LFortran 0.71.0, and the latest supported versions of the other compilers.

The gfortran macOS profile targets Apple Silicon. The native CPU flags in the
gfortran and Intel profiles optimize for the build machine, so the resulting
binaries may not run on other processors.

# Available functions

| function | name(s)               | shapes     | types            | 
|----------|-----------------------|------------|------------------|
| sum      | `fsum` `fsum_kahan`(1,4) |        `1d`|`real32` `real64` |
| dot      | `fprod` `fprod_kahan`(2,4)|        `1d`|`real32` `real64` |
| cos      | `fcos`                | `elemental`|`real32` `real64` |
| sin      | `fsin`                | `elemental`|`real32` `real64` |
| tan      | `ftan`                | `elemental`|`real32` `real64` |
| tanh     | `ftanh`               | `elemental`|`real32` `real64` |
| acos     | `facos`               | `elemental`|`real32` `real64` |
| atan     | `fatan`               | `elemental`|`real32` `real64` |
| erf      | `ferf`                | `elemental`|`real32` `real64` |
| log      | `flog_p3` `flog_p5`   | `elemental`|         `real64` |
| rsqrt(3) | `frsqrt`              | `elemental`|`real32` `real64` |

* (1) fast (and precise) sum for 1D arrays - possibility of including a mask.
    `fsum`: fastest method and at worst, same or 1 order of magnitud more precise than the intrinsic sum. It groups chunks of values in a temporal working batch which is summed up once at the end.
    `fsum_kahan`: Highest precision. It has a precission close to a quadratic sum (for real32 summing with real64, and fo real64 summing with real128). It also uses the chunks principle with an elemental kahan operator applied on top.

* (2) fast (and precise) dot product for 1D arrays - possibility of including a 3rd weighting array.
    `fprod`: fastest method and at worst, 1 order of magnitud more precise than the intrinsic dot_product. runtime can vary between 3X and 8X the intrinsic. It groups chunks of products in a temporal working batch which is summed up once at the end (based on `fsum`).
    `fprod_kahan`: Same idea as `fsum_kahan` but on top of chunked products.
* (3) rsqrt: reciprocal square root $f(x)=1/sqrt(x)$
* (4) In the latest iteration, the kahan kernels were changed by the Neumaier (or Kahan–Babuška-Neumaier sum) for improved accuracy. The final reduction was also changed by a logarithmic reduction which further improves error compensation.

# API documentation

To generate the API documentation for `fast_math` using
[ford](https://github.com/Fortran-FOSS-Programmers/ford) run the following
command:

```shell
ford ford.yml
```

# TODO
* Contribution guidelines
* Polish autodoc

# Elapsed time examples and precision
Warning: The following values are just references as to see how different can they be between different compilers. Actual speed-ups(downs) should be measured under the true use conditions to account for (lack-off) inlinement, etc etc.
<details>
<summary>(Click to unfold) Ubuntu 26 gfortran 15.2.0 > fpm test --profile gfortran-linux</summary>
CPU: Intel(R) Core(TM) i7-8565U CPU @ 1.80GHz   1.99 GHz

|      sum r32 | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           1.0900 |     1.00 |      3.2848E-06 | 
|        kahan |           0.9000 |     1.21 |      0.0000E+00 | 
|        chunk |           0.3400 |     3.21 |      7.0632E-08 | 
 
|      sum r64 | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           1.2000 |     1.00 |      6.0513E-15 | 
|        kahan |           1.0800 |     1.11 |      0.0000E+00 | 
|        chunk |           0.6200 |     1.94 |      8.4377E-17 | 
 
| sum r32 mask | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           3.8700 |     1.00 |      1.5043E-06 | 
|        kahan |           4.4950 |     0.86 |      0.0000E+00 | 
|        chunk |           0.2450 |    15.80 |      5.7340E-08 | 
 
| sum r64 mask | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           3.6300 |     1.00 |      3.0161E-15 | 
|        kahan |           4.9600 |     0.73 |      0.0000E+00 | 
|        chunk |           0.2300 |    15.78 |      2.1094E-17 | 
 
|      dot r32 | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           1.1700 |     1.00 |      3.3059E-06 | 
|        kahan |           1.0900 |     1.07 |      0.0000E+00 | 
|        chunk |           0.2900 |     4.03 |      7.0512E-08 | 
 
|      dot r64 | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           1.2300 |     1.00 |      5.7747E-15 | 
|        kahan |           1.1900 |     1.03 |      0.0000E+00 | 
|        chunk |           0.4200 |     2.93 |      8.0269E-17 | 
 
|        trigo | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|     fsin r32 |           0.6440 |     1.30 |      3.9120E-09 | 
|     fsin r64 |           1.3120 |     1.25 |      3.2759E-16 | 
|    facos r32 |           0.2680 |     2.36 |      5.1764E-06 | 
|    facos r64 |           1.0160 |     2.06 |      2.1848E-15 | 
|    fatan r32 |           1.1600 |     0.50 |      2.7441E-06 | 
|    fatan r64 |           1.7720 |     1.23 |      6.6869E-06 | 

|       hyperb | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    ftanh r32 |           1.6160 |     0.58 |      5.6537E-08 | 
|    ftanh r64 |           1.7680 |     1.81 |      1.3282E-09 | 
|     ferf r32 |           0.3320 |     3.27 |      2.5625E-08 | 
|     ferf r64 |           0.7680 |     2.48 |      9.6298E-08 | 
 
|        rsqrt | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|   frsqrt r32 |           0.1880 |     1.89 |      9.4202E-04 | 
|   frsqrt r64 |           1.4640 |     0.92 |      8.7182E-04 | 
</details>

<details>
<summary>(Click to unfold) Ubuntu 26 ifx 2026.3.0 > fpm test --compiler ifx --flag "-O3 -xHost"</summary>
CPU: Intel(R) Core(TM) i7-8565U CPU @ 1.80GHz   1.99 GHz

|      sum r32 | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           0.0800 |     1.00 |      1.1024E-07 | 
|        kahan |           0.2900 |     0.28 |      6.3265E-08 | 
|        chunk |           0.0400 |     2.00 |      6.3265E-08 | 
 
|      sum r64 | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           0.1100 |     1.00 |      3.7275E-16 | 
|        kahan |           0.3200 |     0.34 |      1.2919E-16 | 
|        chunk |           0.1600 |     0.69 |      1.2919E-16 | 
 
| sum r32 mask | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           0.1300 |     1.00 |      2.0369E-07 | 
|        kahan |           0.2800 |     0.46 |      5.1067E-08 | 
|        chunk |           0.1250 |     1.04 |      5.1730E-08 | 
 
| sum r64 mask | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           0.2650 |     1.00 |      2.0299E-16 | 
|        kahan |           0.6600 |     0.40 |      8.6078E-17 | 
|        chunk |           0.2000 |     1.33 |      8.2589E-17 | 
 
|      dot r32 | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           0.2800 |     1.00 |      1.9762E-07 | 
|        kahan |           0.1900 |     1.47 |      6.6726E-08 | 
|        chunk |           0.0500 |     5.60 |      6.5386E-08 | 
 
|      dot r64 | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           0.1900 |     1.00 |      3.7885E-16 | 
|        kahan |           0.3600 |     0.53 |      1.2207E-16 | 
|        chunk |           0.1700 |     1.12 |      1.1875E-16 | 
 
|        trigo | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|     fsin r32 |           2.0800 |     0.27 |      1.7630E-08 | 
|     fsin r64 |           2.5600 |     0.73 |      1.1969E-16 | 
|    facos r32 |           1.6880 |     0.66 |      1.2234E-06 | 
|    facos r64 |           1.7760 |     1.24 |      2.1085E-11 | 
|    fatan r32 |           2.0840 |     0.28 |      6.2832E-06 | 
|    fatan r64 |           2.2000 |     1.02 |      6.6869E-06 | 
 
|       hyperb | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    ftanh r32 |           1.9720 |     0.56 |      1.1464E-08 | 
|    ftanh r64 |           2.1440 |     1.89 |      1.3282E-09 | 
|     ferf r32 |           2.5600 |     0.35 |      6.1180E-07 | 
|     ferf r64 |           2.6960 |     0.74 |      9.6298E-08 | 
 
|        rsqrt | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|   frsqrt r32 |           1.6240 |     0.16 |      9.4032E-04 | 
|   frsqrt r64 |           1.8560 |     0.75 |      8.7360E-04 | 
</details>

<details>
<summary>(Click to unfold) Ubuntu 26 nvfortran 26.11ng > fpm test --compiler nvfortran --flag "-O3 -Mpreprocess"</summary>
CPU: Intel(R) Core(TM) i7-8565U CPU @ 1.80GHz   1.99 GHz

|      sum r32 | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           0.9900 |     1.00 |      3.2971E-06 | 
|        kahan |           0.2700 |     3.67 |      0.0000E+00 | 
|        chunk |           0.0600 |    16.50 |      6.7055E-08 | 
 
|      sum r64 | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           1.1000 |     1.00 |      6.0492E-15 | 
|        kahan |           0.5100 |     2.16 |      0.0000E+00 | 
|        chunk |           0.1600 |     6.88 |      8.3933E-17 | 
 
| sum r32 mask | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           3.4850 |     1.00 |      1.6699E-06 | 
|        kahan |           4.3550 |     0.80 |      0.0000E+00 | 
|        chunk |           0.1450 |    24.03 |      5.5015E-08 | 
 
| sum r64 mask | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           3.6450 |     1.00 |      3.0467E-15 | 
|        kahan |           4.4650 |     0.82 |      0.0000E+00 | 
|        chunk |           0.2850 |    12.79 |      2.1205E-17 | 
 
|      dot r32 | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           1.2100 |     1.00 |      3.2465E-06 | 
|        kahan |           0.5100 |     2.37 |      0.0000E+00 | 
|        chunk |           0.0800 |    15.12 |      6.9976E-08 | 
 
|      dot r64 | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    intrinsic |           1.1700 |     1.00 |      6.1142E-15 | 
|        kahan |           0.7700 |     1.52 |      0.0000E+00 | 
|        chunk |           0.1700 |     6.88 |      8.7708E-17 | 
 
|        trigo | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|     fsin r32 |           3.8800 |     0.24 |      3.0414E-07 | 
|     fsin r64 |           5.1640 |     0.45 |      7.9143E-17 | 
|    facos r32 |           2.3320 |     0.37 |      2.9761E-06 | 
|    facos r64 |           3.3880 |     0.73 |      3.4929E-15 | 
|    fatan r32 |           2.6560 |     0.34 |      3.0695E-06 | 
|    fatan r64 |           3.8920 |     0.63 |      6.6869E-06 | 
 
|       hyperb | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|    ftanh r32 |           2.8240 |     0.45 |      5.7011E-08 | 
|    ftanh r64 |           4.2920 |     0.88 |      1.3282E-09 | 
|     ferf r32 |           3.5920 |     2.06 |      7.1144E-08 | 
|     ferf r64 |           5.0440 |     7.38 |      9.6298E-08 | 
 
|        rsqrt | <time> [ns/eval] | Speed-Up | relative error  |
|--------------|------------------|----------|-----------------| 
|   frsqrt r32 |           2.1520 |     0.23 |      9.4112E-04 | 
|   frsqrt r64 |           3.6640 |     0.45 |      8.9935E-04 | 
</details>

# Acknowledgement

* Compilation of this library was possible thanks to [Transvalor S.A.](https://www.transvalor.com/en/homepage) research activities. 
* Part of this library is based on the work of [Perini and Reitz](https://doi.org/10.1016/j.combustflame.2018.04.013), that was funded through the Sandia National Laboratories by the U.S. Department of Energy, Office of Vehicle Technologies, program managers Leo Breton, Gupreet Singh.
* The [fortran lang community](https://fortran-lang.discourse.group/) discussions such as [Some Intrinsic SUMS](https://fortran-lang.discourse.group/t/some-intrinsic-sums/5760) and [fastGPT](https://fortran-lang.discourse.group/t/fastgpt-faster-than-pytorch-in-300-lines-of-fortran/5385)

Contribution of open-source developers:

[jalvesz](https://github.com/jalvesz)

[perazz](https://github.com/perazz)
