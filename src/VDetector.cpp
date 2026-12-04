//
// VDetector.cpp
//
// Adapted from Quentin Riffard by Jacob Cutter, May 8, 2018

// *********************************************************************
// THIS DEFAULT VIRTUAL DETECTOR SHOULD ONLY BE MODIFIED BY DEVELOPERS.
// PLEASE DEFINE YOUR OWN DETECTOR (see DetectorExample_XENON10.hh).
// *********************************************************************

#include "VDetector.hh"

#include <cmath>

#include "NEST.hh"  // PULSEHEIGHT, PULSE_WIDTH, SAMPLE_SIZE and RandomGen

VDetector::VDetector() { Initialization(); }

VDetector::~VDetector() = default;

void VDetector::Initialization() {}

std::vector<double> VDetector::SinglePEWaveForm(double area, double t0) {
  std::vector<double> PEperBin;

  double threshold = PULSEHEIGHT;  // photo-electrons
  double sigma = PULSE_WIDTH;      // ns
  area *= 10. * (1. + threshold);
  double amplitude = area / (sigma * sqrt(2. * M_PI));  // assumes perfect Gaussian
  double signal;

  // Fine steps choose a random digitisation start; the pulse is then sampled every SAMPLE_SIZE
  double tStep1 = SAMPLE_SIZE / 1e2;  // ns, much smaller than the sample size
  double tStep2 = SAMPLE_SIZE;        // ns; 1 over digitization rate, 100 MHz assumed here

  double time = -5. * sigma;
  bool digitizeMe = false;
  while (true) {
    // time * time rather than pow(time, 2.): same value, but never a library call
    signal = amplitude * exp(-(time * time) / (2. * sigma * sigma));
    if (signal < threshold) {
      if (digitizeMe) break;
    } else {
      if (digitizeMe) {
        PEperBin.push_back(signal);
      } else if (RandomGen::rndm()->rand_uniform() < 2. * (tStep1 / tStep2)) {
        PEperBin.push_back(time + t0);
        PEperBin.push_back(signal);
        digitizeMe = true;
      }
    }
    if (digitizeMe)
      time += tStep2;
    else
      time += tStep1;
    if (time > 5. * sigma) break;
  }

  return PEperBin;
}
