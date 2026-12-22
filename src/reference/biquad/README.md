# BiQuad filter functions

These functions were borrowed from the LADSPA project, see [COPYING](COPYING) and [AUTHORS](AUTHORS).

If x[n] represents the nth input to the filter and y[n] is the nth output of the filter, then the biquad is implemented as follows:

```c++
y[n] = b0 * x[n] 
     + b1 * x[n - 1] + b2 * x[n - 2] 
     + a1 * y[n - 1] + a2 * y[n - 2]
```

This means that the nth output is a linear function of the nth input, the
previous 2 and outputs.

The AudioFilter library uses the following calculation for a filter of order 2:

```c++
y[n] = X[0] * x[n] 
     + X[1] * x[n - 1] + ... + X[M] * x[n - 2] 
     + Y[1] * y[n - 1] + ... + Y[M] * y[n - 2]
```

This means that the reference implementation can be used with the transformation:

* X[0] = b0
* X[1] = b1
* X[2] = b2
* Y[1] = a1
* Y[2] = a2
