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
#include <stdexcept>

#include "NEST.hh"  // PULSEHEIGHT, PULSE_WIDTH, SAMPLE_SIZE and RandomGen

VDetector::VDetector() { Initialization(); }

VDetector::~VDetector() = default;

void VDetector::Initialization() {}

void VDetector::set_SinglePEPulse(const std::vector<double>& times_ns,
                                  const std::vector<double>& amplitude) {
  if (times_ns.size() != amplitude.size() or times_ns.size() < 2)
    throw std::invalid_argument("set_SinglePEPulse: need at least 2 times and as many amplitudes");
  for (size_t i = 1; i < times_ns.size(); ++i)
    if (not (times_ns[i] > times_ns[i - 1]))
      throw std::invalid_argument("set_SinglePEPulse: times must be strictly increasing");
  for (double value : amplitude)
    if (not std::isfinite(value) or value < 0.)
      throw std::invalid_argument("set_SinglePEPulse: amplitudes must be finite and non-negative");

  // Area of the piecewise-linear shape (trapezoids), used to normalise it to 1
  double area = 0.;
  for (size_t i = 1; i < times_ns.size(); ++i)
    area += 0.5 * (amplitude[i - 1] + amplitude[i]) * (times_ns[i] - times_ns[i - 1]);
  if (not (area > 0.)) throw std::invalid_argument("set_SinglePEPulse: the pulse has zero area");

  pulseTableTimes = times_ns;
  pulseTableShape.resize(amplitude.size());
  for (size_t i = 0; i < amplitude.size(); ++i) pulseTableShape[i] = amplitude[i] / area;
}

void VDetector::clear_SinglePEPulse() {
  pulseTableTimes.clear();
  pulseTableShape.clear();
}

double VDetector::SinglePEPulse(double t_ns) {
  if (pulseTableTimes.empty()) {
    return exp(-(t_ns * t_ns) / (2. * pulseWidth * pulseWidth)) / (pulseWidth * sqrt(2. * M_PI));
  }
  if (t_ns < pulseTableTimes.front() or t_ns > pulseTableTimes.back()) return 0.;
  size_t upper = size_t(std::upper_bound(pulseTableTimes.begin(), pulseTableTimes.end(), t_ns) -
                        pulseTableTimes.begin());
  if (upper == pulseTableTimes.size()) upper = pulseTableTimes.size() - 1;
  const size_t lower = upper - 1;
  const double fraction = (t_ns - pulseTableTimes[lower]) / (pulseTableTimes[upper] - pulseTableTimes[lower]);
  return pulseTableShape[lower] + fraction * (pulseTableShape[upper] - pulseTableShape[lower]);
}

std::pair<double, double> VDetector::SinglePEPulseExtent() {
  if (not pulseTableTimes.empty()) return {pulseTableTimes.front(), pulseTableTimes.back()};
  return {-5. * pulseWidth, 5. * pulseWidth};
}

std::vector<double> VDetector::SinglePEWaveForm(double area, double t0) {
  std::vector<double> PEperBin;

  double threshold = PULSEHEIGHT;  // photo-electrons
  area *= 10. * (1. + threshold);  // amplitude per 10 ns sample is area times the shape per ns
  double signal;

  // Fine steps choose a random digitisation start; the pulse is then sampled every SAMPLE_SIZE
  double tStep1 = SAMPLE_SIZE / 1e2;  // ns, much smaller than the sample size
  double tStep2 = SAMPLE_SIZE;        // ns; 1 over digitization rate, 100 MHz assumed here

  const std::pair<double, double> extent = SinglePEPulseExtent();
  double time = extent.first;
  bool digitizeMe = false;
  while (true) {
    signal = area * SinglePEPulse(time);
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
    if (time > extent.second) break;
  }

  return PEperBin;
}
