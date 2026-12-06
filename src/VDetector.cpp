//
// VDetector.cpp
//
// Adapted from Quentin Riffard by Jacob Cutter, May 8, 2018

// *********************************************************************
// THIS DEFAULT VIRTUAL DETECTOR SHOULD ONLY BE MODIFIED BY DEVELOPERS.
// PLEASE DEFINE YOUR OWN DETECTOR (see DetectorExample_XENON10.hh).
// *********************************************************************

#include "VDetector.hh"

#include <algorithm>
#include <cmath>
#include <numeric>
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

std::vector<int> VDetector::AssignChannels(int numPhotoelectrons, double x, double y, double z,
                                           bool isS2) {
  const double bottomFraction = FitTBA(x, y, z)[isS2 ? 1 : 0];
  const int numBottom = std::min(get_numBottomPMTs(), numPMTs);
  const int numTop = numPMTs - numBottom;

  // A uniformly random channel among count channels starting at first
  auto random_channel = [](int first, int count) {
    int offset = int(RandomGen::rndm()->rand_uniform() * count);
    return first + std::min(offset, count - 1);
  };

  std::vector<int> channels(std::max(numPhotoelectrons, 0));
  for (int& channel : channels) {
    bool bottom = RandomGen::rndm()->rand_uniform() < bottomFraction;
    if (numTop <= 0) bottom = true;
    if (numBottom <= 0) bottom = false;
    if (bottom)
      channel = random_channel(0, std::max(numBottom, 1));
    else
      channel = random_channel(numBottom, numTop);
  }
  return channels;
}

double VDetector::SinglePEPulseIntegral(double t0_ns, double t1_ns) {
  // Composite Simpson's rule with 4 intervals
  const int intervals = 4;
  const double step = (t1_ns - t0_ns) / intervals;
  double sum = SinglePEPulse(t0_ns) + SinglePEPulse(t1_ns);
  for (int i = 1; i < intervals; ++i) {
    const double weight = (i % 2 == 1) ? 4. : 2.;
    sum += weight * SinglePEPulse(t0_ns + i * step);
  }
  return sum * step / 3.;
}

double VDetector::SampleNoise(int channel) {
  if (waveformNoise <= 0.) return 0.;
  return RandomGen::rndm()->rand_gauss(0., waveformNoise, false);
}

Waveform VDetector::MakeWaveform(const std::vector<double>& times_ns,
                                 const std::vector<double>& areas_phe,
                                 const std::vector<int>& channels) {
  const size_t numPhotoelectrons = times_ns.size();
  if (areas_phe.size() != numPhotoelectrons or channels.size() != numPhotoelectrons)
    throw std::invalid_argument("MakeWaveform: times, areas and channels must have the same length");

  Waveform waveform;
  const double sampleWidth = SAMPLE_SIZE;
  waveform.sampleWidth_ns = sampleWidth;
  // Sample k covers [(k - 0.5), (k + 0.5)) * sampleWidth
  auto sample_index = [sampleWidth](double t) { return int64_t(std::floor(t / sampleWidth + 0.5)); };

  const std::pair<double, double> extent = SinglePEPulseExtent();
  const int64_t preSamples = std::max(podPreSamples, 0);
  const int64_t postSamples = std::max(podPostSamples, 0);
  const double groupGap = double(preSamples + postSamples + 1) * sampleWidth;

  // Photoelectrons ordered by channel, then by arrival time
  std::vector<size_t> order(numPhotoelectrons);
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
    if (channels[a] != channels[b]) return channels[a] < channels[b];
    return times_ns[a] < times_ns[b];
  });

  size_t first = 0;
  while (first < numPhotoelectrons) {
    // A group is a run of photoelectrons on one channel whose pulses could share a pod
    const int channel = channels[order[first]];
    double groupEnd = times_ns[order[first]] + extent.second;
    size_t last = first;
    while (last + 1 < numPhotoelectrons) {
      const size_t next = order[last + 1];
      if (channels[next] != channel) break;
      if (times_ns[next] + extent.first > groupEnd + groupGap) break;
      groupEnd = std::max(groupEnd, times_ns[next] + extent.second);
      ++last;
    }

    const int64_t groupFirstSample = sample_index(times_ns[order[first]] + extent.first) - preSamples;
    const int64_t groupLastSample = sample_index(groupEnd) + postSamples;
    std::vector<double> amplitude(size_t(groupLastSample - groupFirstSample + 1), 0.);

    // Each pulse is integrated over the samples it spans, then scaled so its samples hold
    // exactly its area (integration error and tails beyond the extent are not lost)
    std::vector<double> shares;
    for (size_t i = first; i <= last; ++i) {
      const double t = times_ns[order[i]];
      const double area = areas_phe[order[i]];
      const int64_t firstSample = sample_index(t + extent.first);
      const int64_t lastSample = sample_index(t + extent.second);
      shares.assign(size_t(lastSample - firstSample + 1), 0.);
      double totalShare = 0.;
      for (int64_t k = firstSample; k <= lastSample; ++k) {
        const double sampleStart = std::max((double(k) - 0.5) * sampleWidth - t, extent.first);
        const double sampleEnd = std::min((double(k) + 0.5) * sampleWidth - t, extent.second);
        const double share = sampleEnd > sampleStart ? SinglePEPulseIntegral(sampleStart, sampleEnd) : 0.;
        shares[size_t(k - firstSample)] = share;
        totalShare += share;
      }
      if (not (totalShare > 0.)) continue;
      for (int64_t k = firstSample; k <= lastSample; ++k)
        amplitude[size_t(k - groupFirstSample)] += area * shares[size_t(k - firstSample)] / totalShare;
    }

    for (double& sample : amplitude) {
      sample += SampleNoise(channel);
      if (sample > saturation) {
        waveform.saturatedArea += sample - saturation;
        sample = saturation;
      }
    }

    // Pods: samples above threshold, widened by the pre/post samples, merged where they touch
    const int64_t numSamples = int64_t(amplitude.size());
    int64_t podStart = -1;
    int64_t podEnd = -1;
    auto close_pod = [&]() {
      if (podStart < 0) return;
      WaveformPod pod;
      pod.channel = channel;
      pod.firstSample = groupFirstSample + podStart;
      pod.amplitude.assign(amplitude.begin() + podStart, amplitude.begin() + podEnd + 1);
      waveform.pods.push_back(std::move(pod));
      podStart = -1;
    };
    for (int64_t k = 0; k < numSamples; ++k) {
      if (not (amplitude[size_t(k)] > podThreshold)) continue;
      const int64_t start = std::max<int64_t>(k - preSamples, 0);
      const int64_t end = std::min<int64_t>(k + postSamples, numSamples - 1);
      if (podStart >= 0 and start > podEnd + 1) close_pod();
      if (podStart < 0) podStart = start;
      podEnd = end;
    }
    close_pod();

    first = last + 1;
  }
  return waveform;
}
