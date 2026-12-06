//
// VDetector.hh
//
// Adapted from Quentin Riffard by Jacob Cutter, May 8, 2018

// *********************************************************************
// THIS DEFAULT VIRTUAL DETECTOR SHOULD ONLY BE MODIFIED BY DEVELOPERS.
// PLEASE DEFINE YOUR OWN DETECTOR (see DetectorExample_XENON10.hh, or
// the LUX Run03 detector header file: they each explain the units too).
// *********************************************************************

#include <string>
#ifndef VDetector_hh
#define VDetector_hh 1

#include <cstdint>
#include <utility>
#include <vector>

// One run of consecutive samples on one channel, kept because it passed the pod threshold
struct WaveformPod {
  int channel;
  int64_t firstSample;            // sample k is centred on k * sampleWidth_ns after the interaction
  std::vector<double> amplitude;  // phe per sample
};

// Zero-suppressed waveform of one S1 or S2, as built by VDetector::MakeWaveform
struct Waveform {
  double sampleWidth_ns = 0.;
  std::vector<WaveformPod> pods;
  double saturatedArea = 0.;  // phe removed by clipping samples at the saturation level
};

class VDetector {
 public:
  VDetector();
  virtual ~VDetector();
  virtual void Initialization();

  // "Get Functions"
  std::string getName() const {return name;}
  // Primary Scintillation (S1) parameters
  double get_g1() const { return g1; }
  double get_sPEres() const { return sPEres; }
  double get_sPEthr() const { return sPEthr; }
  double get_sPEeff() const { return sPEeff; }
  const double* get_noiseBaseline() { return &noiseBaseline[0]; }
  const double* get_noiseLinear() { return &noiseLinear[0]; }
  const double* get_noiseQuadratic() { return &noiseQuadratic[0]; }
  double get_P_dphe() const { return P_dphe; }

  bool get_OldW13eV() const { return OldW13eV; }
  double get_coinWind() const { return coinWind; }
  int get_coinLevel() const { return coinLevel; }
  int get_numPMTs() const { return numPMTs; }
  // Channels [0, numBottomPMTs) are the bottom array; 0 means half of numPMTs
  int get_numBottomPMTs() const { return numBottomPMTs > 0 ? numBottomPMTs : (numPMTs + 1) / 2; }

  // Waveform (digitisation) parameters, in phe per sample
  double get_waveformNoise() const { return waveformNoise; }
  double get_podThreshold() const { return podThreshold; }
  int get_podPreSamples() const { return podPreSamples; }
  int get_podPostSamples() const { return podPostSamples; }
  double get_saturation() const { return saturation; }

  // Single-phe pulse shape parameters
  double get_pulseWidth() const { return pulseWidth; }
  bool has_SinglePEPulseTable() const { return not pulseTableTimes.empty(); }

  // Ionization and Secondary Scintillation (S2) parameters
  double get_g1_gas() const { return g1_gas; }
  double get_s2Fano() const { return s2Fano; }
  double get_s2_thr() const { return s2_thr; }
  double get_E_gas() const { return E_gas; }
  double get_eLife_us() const { return eLife_us; }

  // Thermodynamic Properties
  bool get_inGas() const { return inGas; }
  double get_T_Kelvin() const { return T_Kelvin; }
  double get_p_bar() const { return p_bar; }

  // Data Analysis Parameters and Geometry
  double get_dtCntr() const { return dtCntr; }
  double get_dt_min() const { return dt_min; }
  double get_dt_max() const { return dt_max; }
  double get_radius() const { return radius; }
  double get_radmax() const { return radmax; }
  double get_TopDrift() const { return TopDrift; }
  double get_anode() const { return anode; }
  double get_cathode() const { return cathode; }
  double get_gate() const { return gate; }

  // 2-D (X & Y) Position Reconstruction
  double get_PosResFlat() const { return PosResFlat; }
  double get_PosResBase() const { return PosResBase; }

  // Xenon properties
  double get_molarMass() const { return molarMass; }

  // "Set Functions"
  // Primary Scintillation (S1) parameters
  void set_g1(double param) { g1 = param; }
  void set_sPEres(double param) { sPEres = param; }
  void set_sPEthr(double param) { sPEthr = param; }
  void set_sPEeff(double param) { sPEeff = param; }
  void set_noiseBaseline(double p1, double p2, double p3, double p4) {
    noiseBaseline[0] = p1;
    noiseBaseline[1] = p2;
    noiseBaseline[2] = p3;
    noiseBaseline[3] = p4;
  }
  void set_noiseLinear(double p1, double p2) {
    noiseLinear[0] = p1;
    noiseLinear[1] = p2;
  }
  void set_noiseQuadratic(double p1, double p2) {
    noiseQuadratic[0] = p1;
    noiseQuadratic[1] = p2;
  }
  void set_P_dphe(double param) { P_dphe = param; }

  void set_OldW13eV(bool param) { OldW13eV = param; }
  void set_coinWind(double param) { coinWind = param; }
  void set_coinLevel(int param) { coinLevel = param; }
  void set_numPMTs(int param) { numPMTs = param; }
  void set_numBottomPMTs(int param) { numBottomPMTs = param; }

  // Waveform (digitisation) parameters, in phe per sample
  void set_waveformNoise(double param) { waveformNoise = param; }
  void set_podThreshold(double param) { podThreshold = param; }
  void set_podPreSamples(int param) { podPreSamples = param; }
  void set_podPostSamples(int param) { podPostSamples = param; }
  void set_saturation(double param) { saturation = param; }

  // Single-phe pulse shape parameters
  void set_pulseWidth(double param) { pulseWidth = param; }  // default Gaussian pulse sigma [ns]
  // Pulse shape from a table: amplitude[i] at times_ns[i] after arrival, any normalisation,
  // linear in between and zero outside the table
  void set_SinglePEPulse(const std::vector<double>& times_ns, const std::vector<double>& amplitude);
  // Back to the default Gaussian pulse of width pulseWidth
  void clear_SinglePEPulse();

  // Ionization and Secondary Scintillation (S2) parameters
  void set_g1_gas(double param) { g1_gas = param; }
  void set_s2Fano(double param) { s2Fano = param; }
  void set_s2_thr(double param) { s2_thr = param; }
  void set_E_gas(double param) { E_gas = param; }
  void set_eLife_us(double param) { eLife_us = param; }

  // Thermodynamic Properties
  void set_inGas(bool param) { inGas = param; }
  void set_T_Kelvin(double param) { T_Kelvin = param; }
  void set_p_bar(double param) { p_bar = param; }

  // Data Analysis Parameters and Geometry
  void set_dtCntr(double param) { dtCntr = param; }
  void set_dt_min(double param) { dt_min = param; }
  void set_dt_max(double param) { dt_max = param; }
  void set_radius(double param) { radius = param; }
  void set_radmax(double param) { radmax = param; }
  void set_TopDrift(double param) { TopDrift = param; }
  void set_anode(double param) { anode = param; }
  void set_cathode(double param) { cathode = param; }
  void set_gate(double param) { gate = param; }

  // 2-D (X & Y) Position Reconstruction
  void set_PosResFlat(double param) { PosResFlat = param; }
  void set_PosResBase(double param) { PosResBase = param; }

  // Xenon properties
  void set_molarMass(double param) { molarMass = param; }

  typedef enum { fold = 0, unfold = 1 } LCE;
  // S1 PDE custom fit for function of z
  // s1polA + s1polB*z[mm] + s1polC*z^2+... (QE included, for binom dist) e.g.
  virtual double FitS1(double, double, double, LCE) { return 1.; }

  // Drift electric field intensity as function of the point in mm
  // For example, use a high-order poly spline
  virtual double FitEF(double, double, double) { return 730.; }
  // Set a custom direction for the electric field (by default constant in Z)
  virtual std::vector<double> FitDirEF(double, double, double) {
    return {0, 0, 1};
  }

  // S2 PDE custom fit for function of r
  // s2polA + s2polB*r[mm] + s2polC*r^2+... (QE included, for binom dist) e.g.
  virtual double FitS2(double, double, LCE) { return 1.; }

  virtual std::vector<double> FitTBA(double, double, double) {
    std::vector<double> TopBotAsym = {0.5, 0.5};
    return TopBotAsym;
  }

  virtual double OptTrans(double, double, double) { return 0.; }

  // Waveform model used by the Waveform S1/S2 modes. Each step can be overridden on
  // its own: which channel a photoelectron lands on, the single-phe pulse shape, the
  // electronics noise, or the whole digitisation and zero suppression (MakeWaveform).

  // Channel of each photoelectron of one S1 (isS2 false) or S2 at (x, y, z) in mm.
  // Default: bottom array with FitTBA's bottom fraction, a uniformly random PMT within the array.
  virtual std::vector<int> AssignChannels(int numPhotoelectrons, double x, double y, double z,
                                          bool isS2);

  // Single-phe pulse shape: amplitude per ns at t_ns after the photoelectron arrives,
  // integrating to 1. Default: the table from set_SinglePEPulse if given, else a Gaussian
  // of width pulseWidth. Override for an analytic shape.
  virtual double SinglePEPulse(double t_ns);

  // Integral of SinglePEPulse from t0_ns to t1_ns (the share of a one-phe pulse in that
  // interval). Default: Simpson's rule on SinglePEPulse; override with an exact integral if known.
  virtual double SinglePEPulseIntegral(double t0_ns, double t1_ns);

  // Times [ns, relative to arrival] outside which the pulse is negligible
  virtual std::pair<double, double> SinglePEPulseExtent();

  // Electronics noise [phe] added to one sample of one channel. Default: Gaussian of width
  // waveformNoise (no noise, and no random draws, when it is 0).
  virtual double SampleNoise(int channel);

  // Digitised, zero-suppressed waveform of photoelectrons with arrival times [ns], areas [phe]
  // and channels. Default: integrate each pulse over SAMPLE_SIZE samples, add noise, clip at
  // saturation, and keep pods of samples above podThreshold (plus pre/post samples) per channel.
  virtual Waveform MakeWaveform(const std::vector<double>& times_ns,
                                const std::vector<double>& areas_phe,
                                const std::vector<int>& channels);

  // Legacy single-phe pulse, no longer used by NEST's waveforms (kept for existing callers).
  // Returns {start time [ns], amplitude of each SAMPLE_SIZE sample [phe]...}, using
  // SinglePEPulse with a random digitisation start.
  virtual std::vector<double> SinglePEWaveForm(double area, double t0);

 protected:
  std::string name = "VDetector";
  // Primary Scintillation (S1) parameters
  double g1 =
      0.0760;  // phd per S1 phot at dtCntr (not phe). Divide out 2-PE effect
  double sPEres = 0.58;  // single phe resolution (Gaussian assumed)
  double sPEthr =
      0.35;  // POD threshold in phe, usually used IN PLACE of sPEeff
  double sPEeff =
      1.00;  // actual efficiency, can be used in lieu of POD threshold
  double noiseBaseline[4] = {
      0.0,  // baseline noise mean and width in PE (Gaussian)
      0.0,  // baseline noise mean and width in PE (Gaussian)
      0.0,  // EXO noise mean
      0.0   // EXO noise width
  };

  double P_dphe =
      0.2;  // chance 1 photon makes 2 phe instead of 1 in Hamamatsu PMT

  double coinWind = 100;  // S1 coincidence window in ns
  int coinLevel = 2;      // how many PMTs have to fire for an S1 to count
  int numPMTs = 89;       // For coincidence calculation
  int numBottomPMTs = 0;  // channels [0, numBottomPMTs) are the bottom array; 0 means half

  // Waveform (digitisation) parameters, in phe per sample
  double waveformNoise = 0.;    // Gaussian electronics noise per sample (0: none)
  double podThreshold = 0.005;  // a channel's samples are kept around those above this
  int podPreSamples = 2;        // samples kept before the first one above podThreshold
  int podPostSamples = 2;       // samples kept after the last one above podThreshold
  double saturation = 1e300;    // samples are clipped at this amplitude (default: never)

  double pulseWidth = 10.;  // sigma of the default Gaussian single-phe pulse, ns
  // Tabulated single-phe pulse (empty: use the Gaussian); see set_SinglePEPulse
  std::vector<double> pulseTableTimes;
  std::vector<double> pulseTableShape;  // normalised so the pulse integrates to 1

  bool OldW13eV = true;  // for matching EXO-200's W measurement
  //"Linear noise" terms as defined in Dahl thesis and by D. McK
  double noiseLinear[2] = {
      3e-2, 3e-2};  // S1->S1 Gaussian-smeared w/ noiseL[0]*S1. Ditto S2
  double noiseQuadratic[2] = {0.0, 0.0};  //(n)EXO quadratic noise term

  // Ionization and Secondary Scintillation (S2) parameters
  double g1_gas = 0.06;  // phd per S2 photon in gas, used to get SE size
  double s2Fano = 3.61;  // Fano-like fudge factor for SE width
  double s2_thr =
      300.;  // the S2 threshold in phe or PE, *not* phd. Affects NR most
  double E_gas = 12.;  // field in kV/cm between liquid/gas border and anode
  double eLife_us = 2200.;  // the drift electron mean lifetime in micro-seconds

  // Thermodynamic Properties
  bool inGas = false;
  double T_Kelvin = 177.;  // for liquid drift speed calculation
  double p_bar = 2.14;     // gas pressure in units of bars, it controls S2 size
  // if you are getting warnings about being in gas, lower T and/or raise p

  // Data Analysis Parameters and Geometry
  double dtCntr = 40.;  // center of detector for S1 corrections, in usec.
  double dt_min = 20.;  // minimum. Top of detector fiducial volume
  double dt_max = 60.;  // maximum. Bottom of detector fiducial volume

  double radius = 50.;  // millimeters
  double radmax = 50.;

  double TopDrift = 150.;  // mm not cm or us (but, this *is* where dt=0)
  // a z-axis value of 0 means the bottom of the detector (cathode OR bottom
  // PMTs)
  // In 2-phase, TopDrift=liquid/gas border. In gas detector it's GATE, not
  // anode!
  double anode = 152.5;  // the level of the anode grid-wire plane in mm
  // In a gas TPC, this is not TopDrift (top of drift region), but a few mm
  // above it
  double gate = 147.5;  // mm. This is where the E-field changes (higher)
  // in gas detectors, the gate is still the gate, but it's where S2 starts
  double cathode = 1.00;  // mm. Defines point below which events are gamma-X

  // 2-D (X & Y) Position Reconstruction
  double PosResFlat = 3.00;     // constant syst unc in position recon res, mm
  double PosResBase = 70.8364;  // amplitude in mm, divided by sqrt of S2 area

  double molarMass = 131.293;  // molar mass, g/mol
};
#endif
