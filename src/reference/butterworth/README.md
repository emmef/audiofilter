# Recursive digital filter functions

Butterworth coefficient calculation was borrowed from this library by Exstrom Laboratories LLC; 
see [LICENSE](LICENSE.md).

## Implementation notes

For more details, see the [explanation](iir.txt) of the library itself.

This library assumes that if x[n] represents the nth input to the filter and y[n] is the nth output of the filter then a general iir filter is implemented as follows:

```c++
y[n] = c0*x[n] 
    + (c1 * x[n - 1] + ... + cM * x[n - M]) 
    - (d1 * y[n - 1] + ... + dN * y[n - N])
```

This means that the nth output is a linear function of the nth input, the
previous _M_ inputs, and the previous _N_ outputs. The _c_ and _d_ coefficients are
calculated to give the filter a specific frequency response. The number of
coefficients, _M_ and _N_, will vary depending on the type of filter.

### Number of previous inputs and outputs used

In the used calculation, the number of used older samples, _M_ for _x_ and _N_ for _Y_  can be different for _x_ and for _y_.

However, the provided Butterworth coefficients always use _N_ == _M_. 

This leads to the following calculation:

```c++
y[n] = c0*x[n] 
    + (c1 * x[n - 1] + ... + cM * x[n - M]) 
    - (d1 * y[n - 1] + ... + dM * y[n - M])
```

### Sign of _y_ coefficients.

The AudioFilter library uses the following calculation for a filter with order _M_: 

```c++
y[n] = X[0] * x[n] 
     + X[1] * x[n - 1] + ... + X[M] * x[n - M] 
     + Y[1] * y[n - 1] + ... + Y[M] * y[n - N]
```

This means that the nth output is a linear function of the nth input, the
previous _M_ inputs and outputs. The _X_ and _Y_ coefficients are
calculated to give the filter a specific frequency response.

The AudioFilter library therefore will swap the sign of the _Y_ coefficients for previous _y_ values.
