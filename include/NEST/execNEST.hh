#ifndef __EXECNEST_H__
#define __EXECNEST_H__ 1

#include "NEST.hh"

#include <optional>

using namespace std;
using namespace NEST;


class NESTObservableArray {
  public:
    NESTObservableArray(){};
    ~NESTObservableArray() = default;

    void store_signals(
      double energy,
      std::vector<double> pos,
      std::vector<double> smearPos,
      NESTresult result,
      std::vector<double> s1,
      std::vector<double> s2,
      std::vector<int64_t> s1_wf_time,
      std::vector<double> s1_wf_amp,
      std::vector<int64_t> s2_wf_time,
      std::vector<double> s2_wf_amp
    );

    // Stores one event's per-channel S1 and S2 pods, flattened to one entry per sample
    void store_pods(const Waveform& s1Waveform, const Waveform& s2Waveform);

    // Truth 
    std::vector<double> energy_kev;
    std::vector<double> x_mm;
    std::vector<double> y_mm;
    std::vector<double> z_mm;

    // Reconstructed position used for the S1 and S2 corrections
    std::vector<double> x_smeared_mm;
    std::vector<double> y_smeared_mm;

    // Quanta
    std::vector<int> n_electrons;
    std::vector<int> n_photons;

    // S1
    std::vector<int> s1_nhits; // MC-true integer hits in same OR different PMTs, NO double phe effect
    std::vector<int> s1_nhits_dpe; // MC-true integer hits WITH double phe effect (Nphe > nHits) 
    std::vector<int> s1_nhits_thr; // nHits post coincidence window and single PE eff! 
    std::vector<double> s1r_phe; // smeared DAQ pulse areas in phe, NO XYZ correction   
    std::vector<double> s1c_phe; // same as s1r_phe WITH XYZ correction 
    std::vector<double> s1r_phd; // same as s1r_phe, adjusted/corrected *downward* for 2-PE effect (LUX phd units)   
    std::vector<double> s1c_phd; // same as s1r_phd, but XYZ-corrected   
    std::vector<double> s1r_spike; // spike count, NO XYZ correction   
    std::vector<double> s1c_spike; // spike count, WITH XYZ correction   
    std::vector<bool> s1_passed; // false if GetS1 flagged a failed coincidence (values above are magnitudes)

    std::vector<std::vector<double>> s1_photon_times; // Time that S1 photons reach a PMT (includes undetected photons)

    // S2
    std::vector<int> s2_Nee; // integer number of electrons unabsorbed in liquid then getting extracted
    std::vector<int> s2_Nph; // raw number of photons produced in the gas gap
    std::vector<int> s2_nhits; // MC-true integer hits in same OR different PMTs, NO double phe effect
    std::vector<int> s2_nhits_dpe; // MC-true integer hits WITH double phe effect (Nphe > nHits)
    std::vector<double> s2r_phe; // smeared DAQ pulse areas in phe, NO XYZ correction
    std::vector<double> s2c_phe; // same as s2r_phe WITH XYZ correction
    std::vector<double> s2r_phd; // same s2r_phe, adjusted/corrected *downward* for 2-PE effect (LUX phd units)
    std::vector<double> s2c_phd; // same as s2r_phd, but XYZ-corrected
    std::vector<bool> s2_passed; // false if GetS2 flagged the S2 as below s2_thr (values above are magnitudes)

    // Waveforms
    std::vector<std::vector<int64_t>> s1_waveform_time;
    std::vector<std::vector<double>> s1_waveform_amp;
    std::vector<std::vector<int64_t>> s2_waveform_time;
    std::vector<std::vector<double>> s2_waveform_amp;

    // Per-channel pods from the Waveform modes (empty otherwise): one entry per kept sample
    std::vector<std::vector<int>> s1_pod_channel;
    std::vector<std::vector<int64_t>> s1_pod_time;      // sample centre, ns after the interaction
    std::vector<std::vector<double>> s1_pod_amplitude;  // phe per sample
    std::vector<std::vector<int>> s2_pod_channel;
    std::vector<std::vector<int64_t>> s2_pod_time;
    std::vector<std::vector<double>> s2_pod_amplitude;
};

vector<vector<double>> GetBand(vector<double> S1s, vector<double> S2s,
                               bool resol, int nFold);

void GetEnergyRes(vector<double> Es);

int execNEST(VDetector* detector, double numEvts, const string& type,
             double eMin, double eMax, double inField, string position,
             const string& posiMuon, double fPos, int seed, bool no_seed,
             double dayNumber);

// seed: std::nullopt keeps the generator's current stream instead of reseeding.
// massNum, atomNum: of the recoiling particle (e.g. 4, 2 for alphas); std::nullopt
// means the detector medium. erSkewness: -999 uses the LUX ER skew model, 0 none.
// smearPositions: correct S1 and S2 at an xyResolution-smeared position, as execNEST does.
NESTObservableArray runNESTvec(VDetector* detector,
                               INTERACTION_TYPE scatterType,
                               std::vector<double> eList,
                               std::vector<std::vector<double>> pos3dxyz,
                               double inField = -1.0, std::optional<int64_t> seed = 0,
                               std::vector<double> ERYieldsParam = default_ERYieldsParam,
                               std::vector<double> NRYieldsParam = default_NRYieldsParam,
                               std::vector<double> NRERWidthsParam = default_NRERWidthsParam,
                               S1CalculationMode s1mode = NEST::S1CalculationMode::Full,
                               S2CalculationMode s2mode = NEST::S2CalculationMode::Full,
                               bool calculate_times = false,
                               std::optional<double> massNum = std::nullopt,
                               std::optional<double> atomNum = std::nullopt,
                               double erSkewness = -999.,
                               bool smearPositions = false);
#endif
