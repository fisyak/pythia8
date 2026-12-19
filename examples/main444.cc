// main444.cc is a part of the PYTHIA event generator.
// Copyright (C) 2026 Torbjorn Sjostrand.
// PYTHIA is licenced under the GNU GPL v2 or later, see COPYING for details.
// Please respect the MCnet Guidelines, see GUIDELINES for details.

// Authors: Christian Bierlich <christian.bierlich@fysik.lu.se>

// Keywords: hadronization; colour reconnection; rope hadronization; heavy ions

// Compare Monash and CR-BLC + flavour ropes in pp and p-Pb. The same rope
// settings are used in both systems: transverse escape extends the soft
// momentum cut, and only the high-colour tension tail is saturated.
// Independently calibrate V0M (pp) or V0A (p-Pb) for each model. Plot the
// class-mean primary multiplicity against light and prompt-charm ratios.
// No Rivet or external data are needed. Run python3 plot444.py afterwards.
// This example plots central values, not statistical uncertainty bands.
// High statistics are needed, especially for Omega and charm baryons.

#include "Pythia8/Pythia.h"
using namespace Pythia8;

//==========================================================================

// Primary species used in the ALICE particle-level definition. Decays of
// these particles are excluded, while strong/EM resonance feed-down remains.

bool primaryId(int id) {
  if (id > 1000000000) return true;
  switch (id) {
    case 11: case 13: case 22: case 211: case 321: case 310: case 130:
    case 2212: case 2112: case 3122: case 3112: case 3222: case 3312:
    case 3322: case 3334: case 12: case 14: case 16: return true;
  }
  return false;
}

//--------------------------------------------------------------------------

// Follow the first parent, ignoring documentation and partonic copies.

bool isPrimary(const Event& event, int i) {
  if (!primaryId(event[i].idAbs())) return false;
  int status = event[i].statusHepMC();
  if (status != 1 && status != 2) return false;
  while (true) {
    vector<int> mothers = event[i].motherList();
    if (mothers.empty()) return true;
    i = *min_element(mothers.begin(), mothers.end());
    if (i <= 0) return true;
    status = event[i].statusHepMC();
    if (status == 3 || status == 4) return true;
    if (status == 0 || (status >= 11 && status <= 200)) continue;
    if (primaryId(event[i].idAbs()) || status != 2) return false;
  }
}

//--------------------------------------------------------------------------

// Retain strong/EM charm feed-down but veto beauty-hadron decay chains.

bool fromBottom(const Event& event, int i) {
  vector<int> mothers = event[i].motherList();
  while (!mothers.empty()) {
    int m = mothers.back();
    mothers.pop_back();
    if (m <= 0 || !event[m].isHadron()) continue;
    int id = event[m].idAbs();
    if ((id / 100) % 10 == 5 || (id / 1000) % 10 == 5) return true;
    vector<int> next = event[m].motherList();
    mothers.insert(mothers.end(), next.begin(), next.end());
  }
  return false;
}

//--------------------------------------------------------------------------

// Forward charged multiplicities and the pp INEL>0 requirement, in the lab.

vector<int> activity(const Event& event) {
  vector<int> n(3, 0);
  for (int i = 0; i < event.size(); ++i) {
    const Particle& p = event[i];
    if (!p.isFinal() || !p.isCharged()) continue;
    double eta = p.eta();
    if (eta > 2.8 && eta < 5.1) ++n[0];
    if (eta > -3.7 && eta < -1.7) ++n[1];
    if (abs(eta) < 1.) ++n[2];
  }
  return n;
}

//--------------------------------------------------------------------------

// Linear interpolation of the decreasing, generated V0 percentile map.
// Include the calibration overflow in the cumulative integral.

double percentile(const Hist& calibration, double value) {
  int n = calibration.getBinNumber();
  double width = calibration.getBinWidth();
  int i = int(value / width);
  if (i >= n) return 0.;
  double above = calibration.getBinContent(n + 1);
  for (int j = i + 2; j <= n; ++j)
    above += calibration.getBinContent(j);
  double fraction = value / width - i;
  return 100. * (above + (1. - fraction)
    * calibration.getBinContent(i + 1)) / calibration.getWeightSum();
}

//--------------------------------------------------------------------------

// Fresh generator for each calibration/physics pass and each model/system.

bool setup(Pythia& pythia, bool pPb, bool ropes, int seed) {
  bool valid = true;
  for (string setting : {"Tune:pp = 14", "Print:quiet = on",
       "Next:numberCount = 0", "HadronLevel:Rescatter = off",
       "Random:setSeed = on"})
    valid = pythia.readString(setting) && valid;
  valid = pythia.readString("Random:seed = " + to_string(seed)) && valid;

  // Pb travels along +z: V0A is the Pb-going activity estimator.
  if (pPb) {
    for (string setting : {"Beams:frameType = 2",
         "Beams:idA = 1000822080", "Beams:idB = 2212",
         "Beams:eA = 1577.", "Beams:eB = 4000.",
         "HeavyIon:SigFitNGen = 0", "HeavyIon:SigFitDefAvNDb = 1.12",
         "HeavyIon:SigFitDefPar = 1.61,13.45,0.18"})
      valid = pythia.readString(setting) && valid;
  } else {
    valid = pythia.readString("Beams:eCM = 13000.") && valid;
    valid = pythia.readString("SoftQCD:inelastic = on") && valid;
  }

  // The paper's (2611.20705) combined colour-reconnection and rope
  // prescription. Keep zero-strength shoving on: it supplies the
  // existing free propagation.
  if (ropes)
    for (string setting : {"MultiPartonInteractions:pT0Ref = 2.15",
         "BeamRemnants:remnantMode = 1", "BeamRemnants:saturation = 5",
         "ColourReconnection:mode = 1",
         "ColourReconnection:allowDoubleJunRem = off",
         "ColourReconnection:m0 = 0.3",
         "ColourReconnection:allowJunctions = on",
         "ColourReconnection:junctionCorrection = 1.2",
         "ColourReconnection:timeDilationMode = 2",
         "ColourReconnection:timeDilationPar = 0.18",
         "PartonVertex:setVertex = on",
         "Ropewalk:RopeHadronization = on", "Ropewalk:doFlavour = on",
         "Ropewalk:doShoving = on", "Ropewalk:tInit = 1.5",
         "Ropewalk:deltat = 0.05", "Ropewalk:tShove = 0.1",
         "Ropewalk:gAmplitude = 0.", "Ropewalk:r0 = 0.5",
         "Ropewalk:m0 = 0.2", "Ropewalk:beta = 0.1",
         "Ropewalk:limitMom = on", "Ropewalk:pTcut = 2.",
         "Ropewalk:doTransverseEscape = on", "Ropewalk:pTcutMax = 10.",
         "Ropewalk:pTcutEscapeTime = 1.5",
         "Ropewalk:kappaSaturationStart = 2.",
         "Ropewalk:kappaSaturation = 3."})
      valid = pythia.readString(setting) && valid;
  return valid && pythia.init();
}

//==========================================================================

int main(int argc, char* argv[]) {

  // Optional event counts; all settings and seeds are otherwise in this file.
  int nEvent = 20000, nCalib = 20000;

  // Just run a quick test with low statistics, unless counts are given.
  if (getenv("RUNMAINS_QUICK")) nEvent = nCalib = 200;
  if (argc > 3) return 2;
  for (int i = 1; i < argc; ++i) {
    istringstream input(argv[i]);
    int value;
    char extra;
    if (!(input >> value) || value <= 0 || (input >> extra)) {
      cerr << "Usage: ./main444 [positive events] "
           << "[positive calibration events]" << endl;
      return 2;
    }
    if (i == 1) nEvent = value;
    else nCalib = value;
  }

  // Charge sums for light flavour; charge averages for prompt charm.
  const int nSpecies = 11;
  int ids[nSpecies] = {211, 321, 310, 3122, 3312, 3334,
                      421, 411, 431, 4122, 4132};
  string models[2] = {"Monash", "CR-BLC + ropes"};
  HistPlot plot("plot444");

  // Loop over pp and p-Pb, with independent model-specific calibrations.
  for (int iSystem = 0; iSystem < 2; ++iSystem) {
    bool pPb = iSystem == 1;
    vector<double> edges = pPb ? vector<double>{0, 5, 10, 20, 40, 60, 80, 100}
      : vector<double>{0, 1, 5, 10, 15, 20, 30, 40, 50, 70, 100};
    int nClass = int(edges.size()) - 1;
    Hist events[2], nch[2], counts[2][nSpecies];
    double inclusive[2][5] = {};
    string system = pPb ? "pPb" : "pp";

    for (int iModel = 0; iModel < 2; ++iModel) {
      events[iModel].book("selected event weights", nClass, 0., nClass);
      nch[iModel].book("primary charged multiplicity", nClass, 0., nClass);
      for (int s = 0; s < nSpecies; ++s)
        counts[iModel][s].book("particle counts", nClass, 0., nClass);
      Hist calibration("V0 calibration", 100, 0., pPb ? 500. : 200.);

      for (int pass = 0; pass < 2; ++pass) {
        Pythia pythia;
        if (!setup(pythia, pPb, iModel == 1,
            610000 + 100 * iSystem + 10 * iModel + pass)) return 1;
        int accepted = 0;
        for (int iEvent = 0; iEvent < (pass ? nEvent : nCalib); ++iEvent) {
          if (!pythia.next()) continue;
          ++accepted;
          const Event& event = pythia.event;
          double weight = pythia.info.weight();
          vector<int> v0 = activity(event);
          int estimator = pPb ? v0[0] : v0[0] + v0[1];

          // As in the established calibration analyses, also require V0AND
          // in pp calibration. Physics selection below is INEL>0 for pp.
          if (pass == 0) {
            if (v0[0] && v0[1]) calibration.fill(estimator, weight);
            continue;
          }

          // Per-nucleon beam sum defines the NN rest frame. Positive yCM
          // is proton-going. No global decay switches are changed.
          Vec4 beam = event[1].p() / (pPb ? 208. : 1.) + event[2].p();
          int nCharged = 0;
          double number[nSpecies] = {};
          for (int i = 1; i < event.size(); ++i) {
            const Particle& p = event[i];
            int id = p.idAbs();
            Vec4 momentum = p.p();
            momentum.bstback(beam);
            double y = (pPb ? -1. : 1.) * momentum.rap();
            if ((p.isCharged() || id == 310 || id == 3122 || id == 3312
                || id == 3334) && isPrimary(event, i)) {
              if (p.isCharged() && abs(p.eta()) < .5) ++nCharged;
              if (pPb ? (y > -.5 && y < 0.) : abs(y) < .5)
                for (int s = 0; s < 6; ++s)
                  if (id == ids[s]) ++number[s];
            }
            int s = -1;
            for (int j = 6; j < nSpecies; ++j)
              if (id == ids[j] || (j == 10 && id == 4232)) s = j;
            if (s < 0 || p.pT() >= 50. || fromBottom(event, i)) continue;
            int status = p.statusHepMC();
            if (status != 1 && status != 2) continue;
            bool last = true;
            for (int d : p.daughterList())
              if (event[d].id() == p.id() && event[d].statusHepMC() == 2)
                last = false;
            if (!last || !(pPb ? (y > -.96 && y < .04) : abs(y) < .5))
              continue;
            number[s] += .5;
            inclusive[iModel][s - 6] += .5 * weight;
          }

          // Inclusive charm above is filled before the activity selection.
          if (pPb ? !(v0[0] && v0[1]) : v0[2] == 0) continue;
          double cent = percentile(calibration, estimator);
          int c = 0;
          while (c + 1 < nClass && cent >= edges[c + 1]) ++c;
          events[iModel].fill(c + .5, weight);
          nch[iModel].fill(c + .5, weight * nCharged);
          for (int s = 0; s < nSpecies; ++s)
            counts[iModel][s].fill(c + .5, weight * number[s]);
        }
        cout << "\n" << system << ", " << models[iModel] << ", "
             << (pass ? "physics" : "calibration") << ": "
             << accepted << " events accepted\n";
        pythia.stat();
        if (accepted == 0 || calibration.getWeightSum() <= 0.) return 1;
      }
    }

    // Hist and HistPlot supply the native plotting interface. Export the
    // ratio of accumulated counts at each weighted class-mean multiplicity,
    // not the mean of event-wise ratios or a percentile-bin centre.
    int num[9] = {1, 2, 3, 4, 5, 8, 9, 10, 10};
    int den[9] = {0, 0, 0, 0, 0, 7, 6, 9, 6};
    string label[9] = {"$K^{\\pm}/\\pi^{\\pm}$", "$2K_S^0/\\pi^{\\pm}$",
      "$\\Lambda/\\pi^{\\pm}$", "$\\Xi/\\pi^{\\pm}$",
      "$\\Omega/\\pi^{\\pm}$", "$D_s/D^+$", "$\\Lambda_c/D^0$",
      "$\\Xi_c/\\Lambda_c$", "$\\Xi_c/D^0$"};
    // Separate frames, as in main442, keep rare species and model legends
    // readable. No species-dependent display multipliers are needed.
    for (int r = 0; r < 9; ++r) {
      plot.frame(r ? "" : "fig444-" + system,
        pPb ? "p-Pb at 5.02 TeV" : "pp at 13 TeV",
        "$\\langle dN_{\\mathrm{ch}}/d\\eta\\rangle_{|\\eta|<0.5}$",
        label[r]);
      for (int m = 0; m < 2; ++m) {
        string file = "plot444-" + system + "-" + to_string(m)
                    + "-" + to_string(r) + ".dat";
        ofstream out(file);
        for (int c = nClass; c > 0; --c) {
          double w = events[m].getBinContent(c);
          double d = counts[m][den[r]].getBinContent(c);
          if (w <= 0. || d <= 0.) continue;
          out << nch[m].getBinContent(c) / w << " "
              << (r == 1 ? 2. : 1.)
              * counts[m][num[r]].getBinContent(c) / d << "\n";
        }
        plot.addFile(file, m ? "-,blue" : "--,black", models[m]);
      }
      plot.plot(1., pPb ? 70. : 40., 1e-6, 2., true, true);
    }
    for (int m = 0; m < 2; ++m) {
      cout << "\nMinimum-bias prompt-charm ratios: " << system << ", "
           << models[m] << "\n";
      for (int r = 5; r < 9; ++r) {
        double d = inclusive[m][den[r] - 6];
        if (d > 0.) cout << label[r] << ": "
          << inclusive[m][num[r] - 6] / d << "\n";
      }
    }
  }
  cout << "\nRun python3 plot444.py to produce fig444-pp.pdf and "
       << "fig444-pPb.pdf.\n";
  return 0;
}
