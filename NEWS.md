# hitds3 0.8.1

* `calraw_*` and `calibrate(propagate = TRUE)`: the integration grid was too coarse for many negative
  controls. In tests, P values were off by up to 0.0012 with 84 controls and 0.016 with 300. With 40
  controls, as in `validation/`, the error was below 0.00002. The grid now gets finer with the number of controls.
* `calibrate()` returns NA where a standard error is 0 or negative. It used to calculate a result.

# hitds3 0.8.0

* First public version. Experimental: not yet tested on real clinical data.
* New column `both_calibrations`: the paper's rule holds and the calibration without shrinkage agrees.
* `validation/`: comparison with OHDSI CohortMethod and tests on omock data.
