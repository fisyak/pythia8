// main374.cc is a part of the PYTHIA event generator.
// Copyright (C) 2026 Torbjorn Sjostrand.
// PYTHIA is licenced under the GNU GPL v2 or later, see COPYING for details.
// Please respect the MCnet Guidelines, see GUIDELINES for details.

// Author: Torbjörn Sjöstrand <torbjorn.sjostrand@fysik.lu.se>

// Keywords: top; toponium.

// Study top production processes, using a common setup and analysis.
// (Used in a common DESY study of models.)

#include "Pythia8/Pythia.h"
using namespace Pythia8;


//==========================================================================

int main() {

  // Print tables, produce plots, or both.
  bool doTables = false;
  bool doPlots  = true;

  // First character of table names denotes program used; p8 = Pythia 8.
  string prog = "p8";

  // Generator. Shorthand for the process and event records.
  Pythia pythia;
  Event& process = pythia.process;
  //Event& event   = pythia.event;

  // Read in command file and initialize.
  pythia.readFile("main374.cmnd");
  if (!pythia.init()) return 1;
  int nEvent = pythia.mode("Main:numberOfEvents");
  double nEff = 0.;
  int nErrBeta = 0;
  int nErrChan = 0;

  // Book single histograms for mHat, mt(lightest), and mt(heaviest).
  Hist mttbar( "m(ttbar)", 320, 320., 400.);
  Hist mtLowLight( "mt(lightest)",  120, 150., 180.);
  Hist mtLowHeavy( "mt(heaviest)",  120, 150., 180.);
  Hist mtHighLight( "mt(lightest)", 120, 150., 180.);
  Hist mtHighHeavy( "mt(heaviest)", 120, 150., 180.);

  // Book sets of histograms for overlapping mHat ranges.
  string mHatRange1[3] = {"320-400", "330-355", "300-500"};
  Hist pTtop[2], pTtopPair[2], betatt[2], betaz[2], betatStar[2],
    cTheStar[2], dRll[2], mll[2], mbbll[2], mlbopt[2], yDiff[3], chant[3];
  for(int i = 0; i < 2; ++i) {
    pTtop[i].book( "pT(t)" + mHatRange1[i], 50, 0., 100.);
    pTtopPair[i].book( "pT(t+tbar)" + mHatRange1[i], 50, 0., 100.);
    betatt[i].book("beta_tt" + mHatRange1[i], 50, 0., 1.);
    betaz[i].book("beta_z" + mHatRange1[i], 100, -1.0, 1.0);
    betatStar[i].book("betat*" + mHatRange1[i], 50, 0., 1.);
    cTheStar[i].book( "cos(theta^*)" + mHatRange1[i], 100, -1., 1.);
    dRll[i].book("R(l+, l-)" + mHatRange1[i], 50, 0., 5.);
    mll[i].book("m(l+, l-)" + mHatRange1[i], 100, 0., 400.);
    mbbll[i].book( "m(b+bbar+l+lbar)" + mHatRange1[i], 100, 0., 400.);
    mlbopt[i].book( "m(lb) minimax" + mHatRange1[i], 100, 0., 400.);
  }
  for(int i = 0; i < 3; ++i) {
    yDiff[i].book( "y_t - y_tbar" + mHatRange1[i], 60, -3., 3.);
    chant[i].book( "c_han of t quark" + mHatRange1[i], 6, -1., 1.);
  }

  // Book sets of histograms binned in mHat.
  double mHatBorder2[11] = {300., 320., 330., 340., 345., 350.,
    355., 360., 380., 400., 500.};
  string mHatRange2[10] = {"300-320", "320-330", "330-340", "340-345",
    "345-350", "350-355", "355-360", "360-380", "380-400", "400-500"};
  Hist pStarBin[10], dphiBin[10], chelBin[10];
  for (int i = 0; i < 10; ++i) {
    pStarBin[i].book("p* binned" + mHatRange2[i], 60, 0., 120.);
    dphiBin[i].book("d$\\varphi$ binned" + mHatRange2[i], 18, 0., M_PI);
    chelBin[i].book("c_hel binned" + mHatRange2[i], 6, -1., 1.);
  }

  // Begin event loop. Generate event.
  for (int iEvent = 0; iEvent < nEvent; ++iEvent) {
    if (!pythia.next()) continue;

    // Locations of the t and tbar in the process record.
    int it = 0, itbar = 0;
    for (int i = 0; i < process.size(); ++i) {
      if (process[i].id() ==  6) it = i;
      if (process[i].id() == -6) itbar = i;
    }
    // Locations of W+, b, W-, bbar in the top decays.
    int iWpos = process[it].daughter1();
    int ib    = process[it].daughter2();
    if (process[iWpos].id() != 24) swap(iWpos, ib);
    int iWneg = process[itbar].daughter1();
    int ibbar = process[itbar].daughter2();
    if (process[iWneg].id() != -24) swap(iWneg, ibbar);
    // The W+- decay products, ferm = fermion, anti = antifermion.
    int iWposferm = process[iWpos].daughter1();
    int iWposanti = process[iWpos].daughter2();
    if (process[iWposferm].id() < 0) swap( iWposferm, iWposanti);
    int iWnegferm = process[iWneg].daughter1();
    int iWneganti = process[iWneg].daughter2();
    if (process[iWnegferm].id() < 0) swap( iWnegferm, iWneganti);
    // The l+ is the antifermion from W+, and l- the fermion from W-.
    int iLpos = iWposanti;
    int iLneg = iWnegferm;

    // Basic event properties.
    double wt   = pythia.info.weight();
    Vec4 pttbar = process[it].p() + process[itbar].p();
    double mHat = pttbar.mCalc();
    double mt1  = process[it].m();
    double mt2  = process[itbar].m();

    // Calculate beta variants, pStar and min/max masses.
    double rat1   = pow2( mt1 / mHat);
    double rat2   = pow2( mt2 / mHat);
    double beta   = sqrtpos( pow2(1 - rat1 - rat2) - 4. * rat1 * rat2);
    double beta1  = beta / (1. + rat1 - rat2);
    double beta2  = beta / (1. + rat2 - rat1);
    double beta12 = (beta1 + beta2) / (1. + beta1 * beta2);
    double pStar  = 0.5 * mHat * beta;
    double mtMin  = min( mt1, mt2);
    double mtMax  = max( mt1, mt2);

    // Event properties from the process record.
    double yttbar      = process[it].y() - process[itbar].y();
    double pTtonly     = process[it].pT();
    double pTsum       = pttbar.pT();
    double betattbar   = pttbar.pAbs() / pttbar.e();
    double betazttbar  = pttbar.pz() / pttbar.e();
    double dRlposlneg  = process.RRapPhi( iLpos, iLneg);
    double mlposlneg   = (process[iLpos].p() + process[iLneg].p()).mCalc();
    double mbbllposneg = (process[ib].p() + process[ibbar].p()
      + process[iLpos].p() + process[iLneg].p()).mCalc();
    double dphiposneg  = abs(process[iLpos].phi() - process[iLneg].phi());
    if (dphiposneg > M_PI) dphiposneg = 2. * M_PI - dphiposneg;

    // minimax combination of lepton + b pairing invariant masses.
    double mlb1 = (process[iLneg].p() + process[ib].p()).mCalc();
    double mlb2 = (process[iLpos].p() + process[ibbar].p()).mCalc();
    double mlb3 = (process[iLneg].p() + process[ibbar].p()).mCalc();
    double mlb4 = (process[iLpos].p() + process[ib].p()).mCalc();
    double mlbminimax = min( max(mlb1,mlb2), max(mlb3,mlb4));

    // Boost (copies of) t, tbar, l+, l- to t + tbar rest frame.
    Vec4 ptRest    = process[it].p();
    Vec4 ptbarRest = process[itbar].p();
    Vec4 pLposRest = process[iLpos].p();
    Vec4 pLnegRest = process[iLneg].p();
    ptRest.bstback(    pttbar);
    ptbarRest.bstback( pttbar);
    pLposRest.bstback( pttbar);
    pLnegRest.bstback( pttbar);

    // beta_t* - experimental definition. Compare with one above.
    Vec4 ptResttbar = process[it].p();
    ptResttbar.bstback( process[itbar].p());
    double betaStar = ptResttbar.pAbs() / ptResttbar.e();
    if (abs(betaStar - beta12) > 1e-6) ++nErrBeta;

    // cos(theta*) - experimental definition.
    double cosThetaStar = costheta( ptRest, pttbar);

    // b1 = l+ direction in t rest frame.
    Vec4 b1 = pLposRest;
    b1.bstback( ptRest);
    b1 /= b1.pAbs();
    // b2 = l- direction in tbar rest frame.
    Vec4 b2 = pLnegRest;
    b2.bstback( ptbarRest);
    b2 /= b2.pAbs();
    // k = t quark direction in the ttbar rest frame.
    Vec4 k = ptRest / ptRest.pAbs();

    // chel is dot product of b1 and b2.
    double chel = dot3( b1, b2);

    // chan is more complicated. Set haschan = false if failure.
    bool hasChan = true;
    double chan = 0.;
    double cp = k.pz();
    double sp = sqrt(1. - cp * cp);
    if (sp < 1e-9) {
      hasChan = false;
      ++nErrChan;
    } else {
      double sY = (cp > 0.) ? 1. : -1.;
      Vec4 r( -sY/sp*cp*k.px(), -sY/sp*cp*k.py(), sY/sp*(1.0 - cp*k.pz()), 0.);
      Vec4 n( -sY/sp*k.py(), sY/sp*k.px(), 0., 0.);
      double ckk = dot3(b1, k) * (-dot3(b2, k));
      double crr = dot3(b1, r) * (-dot3(b2, r));
      double cnn = dot3(b1, n) * (-dot3(b2, n));
      chan = ckk - crr - cnn;
    }

    // Fill counters, including error checks.
    nEff += wt;
    if (abs(beta) >= 1. || abs(beta12) >= 1. || abs(betattbar) >= 1.
      || abs(betazttbar) >= 1. || abs(betaStar) >= 1.) ++nErrBeta;
    if (abs(chel) >= 1. || abs(chan) >= 1.) ++nErrChan;

    // Fill single histograms for mHat, mt(lightest), and mt(heaviest).
    mttbar.fill( mHat, wt);
    if (mHat > 320. && mHat < 345.) {
      mtLowLight.fill( mtMin, wt);
      mtLowHeavy.fill( mtMax, wt);
    } else if (mHat > 345. && mHat < 400.) {
      mtHighLight.fill( mtMin, wt);
      mtHighHeavy.fill( mtMax, wt);
    }

    // Fill sets of histograms for overlapping mHat ranges.
    for (int i = 0; i < 3; ++i) {
      if (i == 0 && (mHat < 320. || mHat > 400.)) continue;
      if (i == 1 && (mHat < 330. || mHat > 355.)) continue;
      if (i == 2 && (mHat < 300. || mHat > 500.)) continue;
      yDiff[i].fill( yttbar, wt);
      if (hasChan) chant[i].fill( chan, wt);
      if (i == 2) continue;
      pTtop[i].fill( pTtonly, wt);
      pTtopPair[i].fill( max(pTsum, 1e-3), wt);
      betatt[i].fill( betattbar, wt);
      betaz[i].fill( betazttbar, wt);
      betatStar[i].fill( betaStar, wt);
      cTheStar[i].fill( cosThetaStar, wt);
      dRll[i].fill( dRlposlneg, wt);
      mll[i].fill( mlposlneg, wt);
      mbbll[i].fill( mbbllposneg, wt);
      mlbopt[i].fill( mlbminimax, wt);
    }

    // Fill histograms according to non-overlapping mHat bins.
    for (int i = 0; i < 10; ++i)
    if (mHat > mHatBorder2[i] && mHat < mHatBorder2[i+1]) {
      pStarBin[i].fill( pStar, wt);
      dphiBin[i].fill( dphiposneg, wt);
      chelBin[i].fill( chel, wt);
    }

  // End of event loop.
  }

  // Statistics and total cross section for processes simulated.
  pythia.stat();
  cout << " number of errors in beta calculations     = " << nErrBeta << endl;
  cout << " number of errors in chan/chel calculation = " << nErrChan << endl;
  double sigmaGen = 1e9 * pythia.info.sigmaGen();
  double sigmapb = sigmaGen  / nEff;

  // Normalize histograms: cross section / (number of events) / bin wdth.
  mttbar       *= 4.   * sigmapb;
  mtLowLight   *= 4.   * sigmapb;
  mtLowHeavy   *= 4.   * sigmapb;
  mtHighLight  *= 4.   * sigmapb;
  mtHighHeavy  *= 4.   * sigmapb;
  for (int i = 0; i < 3; ++i) {
    yDiff[i]        *= 10.  * sigmapb;
    chant[i]        *= 3.   * sigmapb;
    if (i == 2) continue;
    pTtop[i]         *= 0.5  * sigmapb;
    pTtopPair[i]     *= 0.5  * sigmapb;
    betatt[i]        *= 50.  * sigmapb;
    betaz[i]         *= 50.  * sigmapb;
    betatStar[i]     *= 50.  * sigmapb;
    cTheStar[i]      *= 50.  * sigmapb;
    dRll[i]          *= 10.  * sigmapb;
    mll[i]           *= 0.25 * sigmapb;
    mbbll[i]         *= 0.25 * sigmapb;
    mlbopt[i]        *= 0.25 * sigmapb;
  }
  for (int i = 0; i < 10; ++i) {
    pStarBin[i] *= 0.5 * sigmapb;
    dphiBin[i]  *= (18./M_PI) * sigmapb;
    chelBin[i]  *= 3. * sigmapb;
  }

  // Print histograms as tables.
  if (doTables) {
  mttbar.table(         prog + "mttbar320-400.table");
  mtLowLight.table(     prog + "mLight320-345.table");
  mtLowHeavy.table(     prog + "mHeavy320-345.table");
  mtHighLight.table(    prog + "mLight345-400.table");
  mtHighHeavy.table(    prog + "mHeavy345-400.table");
  for (int i = 0; i < 3; ++i) {
    yDiff[i].table(     prog + "yDiff"        + mHatRange1[i] + ".table");
    chant[i].table(     prog + "chan"         + mHatRange1[i] + ".table");
    if (i == 2) continue;
    pTtop[i].table(     prog + "pTtop"        + mHatRange1[i] + ".table");
    pTtopPair[i].table( prog + "pTtopPair"    + mHatRange1[i] + ".table");
    betatt[i].table(    prog + "betatt"       + mHatRange1[i] + ".table");
    betaz[i].table(     prog + "betaz"        + mHatRange1[i] + ".table");
    betatStar[i].table( prog + "betatStar"    + mHatRange1[i] + ".table");
    cTheStar[i].table(  prog + "cosThetaStar" + mHatRange1[i] + ".table");
    dRll[i].table(      prog + "dRll"         + mHatRange1[i] + ".table");
    mll[i].table(       prog + "mll"          + mHatRange1[i] + ".table");
    mbbll[i].table(     prog + "mbbll"        + mHatRange1[i] + ".table");
    mlbopt[i].table(    prog + "mlbminimax"   + mHatRange1[i] + ".table");
  }
  for (int i = 0; i < 10; ++i) {
    pStarBin[i].table(  prog + "pStar"        + mHatRange2[i] + ".table");
    dphiBin[i].table(   prog + "dphi"         + mHatRange2[i] + ".table");
    chelBin[i].table(   prog + "chel"         + mHatRange2[i] + ".table");
  }
  }

  // Prepare to plot histograms. Colour palette.
  if (doPlots) {
  HistPlot hpl("plot374");
  string mBinCol2[10] = {"brown", "red", "olive", "orange", "blue",
    "purple", "black", "pink", "green", "cyan"};

  // ttbar mass
  hpl.frame("fig374", "Top pair invariant mass $\\widehat{m}$",
    "$\\widehat{m}$ (GeV)", "d$\\sigma$/d$\\widehat{m}$ (pb/GeV)", 6.4, 4.8);
  hpl.add( mttbar, "h,black", "$\\widehat{m}$");
  hpl.plot();

  // min and max of t and tbar masses, mhat < 345
  hpl.frame("", "Smallest and largest top mass, $\\widehat{m} < 345$ GeV",
    "$m_t$ (GeV)", "d$\\sigma$/d$m_t$ (pb/GeV)", 6.4, 4.8);
  hpl.add( mtLowLight, "h,black", "min($m_{t1}, m_{t2}$)");
  hpl.add( mtLowHeavy, "h,red", "max($m_{t1}, m_{t2}$)");
  hpl.plot();

  // min and max of t and tbar masses, mhat > 345
  hpl.frame("", "Smallest and largest top mass, $\\widehat{m} > 345$ GeV",
    "$m_{\\mathrm{t}}$ (GeV)", "d$\\sigma$/d$m_t$ (pb/GeV)", 6.4, 4.8);
  hpl.add( mtHighLight, "h,black",
    "min($m_{\\mathrm{t1}}, m_{\\mathrm{t2}}$)");
  hpl.add( mtHighHeavy, "h,red",
    "max($m_{\\mathrm{t1}}, m_{\\mathrm{t2}}$)");
  hpl.plot();

  // rapidity difference between t and tbar (with sign)
  hpl.frame("", "Rapidity difference between $t$ and $\\widehat{t}$",
    "$\\Delta y$", "d$\\sigma$/d$\\Delta y$ (pb)", 6.4, 4.8);
  hpl.add( yDiff[0], "h,black", mHatRange1[0]);
  hpl.add( yDiff[1], "h,red",   mHatRange1[1]);
  hpl.add( yDiff[2], "h,blue",  mHatRange1[2]);
  hpl.plot();

  // t and tbar common transverse momentum if no further jets, else average.
  // Also vector sum, where appropriate.
  hpl.frame("", "Transverse momentum of top quark or top pair",
    "$p_{\\perp}$ (GeV)", "d$\\sigma$/d$p_{\\perp}$ (pb/GeV)", 6.4, 4.8);
  hpl.add( pTtop[0], "h,black", "$p_{\\perp t}$ " + mHatRange1[0]);
  hpl.add( pTtop[1], "h,red", "$p_{\\perp t}$ " + mHatRange1[1]);
  hpl.add( pTtopPair[0], "h,blue", "$p_{\\perp t + \\overline{t}}$ "
    + mHatRange1[0]);
  hpl.add( pTtopPair[1], "h,magenta", "$p_{\\perp t + \\overline{t}}$ "
    + mHatRange1[1]);
  hpl.plot(0., 100., 0., 0.1);

  // betatt.
  hpl.frame("", "Absolute velocity of the $t\\overline{t}$ system",
    "$\\beta_{tt}$", "d$\\sigma$/d$\\beta_{tt}$ (pb)", 6.4, 4.8);
  hpl.add( betatt[0], "h,black", mHatRange1[0]);
  hpl.add( betatt[1], "h,red", mHatRange1[1]);
  hpl.plot();

  // betaz.
  hpl.frame("", "Longitudinal velocity of the $t\\overline{t}$ system",
    "$\\beta_z$", "d$\\sigma$/d$\\beta_z$ (pb)", 6.4, 4.8);
  hpl.add( betaz[0], "h,black", mHatRange1[0]);
  hpl.add( betaz[1], "h,red", mHatRange1[1]);
  hpl.plot();

  // beta*
  hpl.frame("", "Velocity of $t$ in the $\\overline{t}$ rest frame",
    "$\\beta^*$", "d$\\sigma$/d$\\beta*$ (pb)", 6.4, 4.8);
  hpl.add( betatStar[0], "h,blue", mHatRange1[0]);
  hpl.add( betatStar[1], "h,magenta", mHatRange1[1]);
  hpl.plot();

  // cos(theta*_top).
  hpl.frame("", "Polar angle cos$\\theta^*$ of the top quark",
    "cos$\\theta^*$", "d$\\sigma$/dcos$\\theta^*$", 6.4, 4.8);
  hpl.add( cTheStar[0], "h,black", mHatRange1[0]);
  hpl.add( cTheStar[1], "h,red", mHatRange1[1]);
  hpl.plot();

  // R separation between leptons.
  hpl.frame("", "$R$ separation between leptons", "$R_{ll}$",
    "d$\\sigma$/d$R_{ll}$ (pb)", 6.4, 4.8);
  hpl.add( dRll[0], "h,black", mHatRange1[0]);
  hpl.add( dRll[1], "h,red", mHatRange1[1]);
  hpl.plot();

  // mass of lepton pair or b + l quartet.
  hpl.frame("", "Invariant masses $m(l^+, l^-)$ and "
    "$m(b, \\overline{b}, l^+, l^-)$", "$m$ (GeV)",
    "d$\\sigma$/d$m$ (pb/GeV)", 6.4, 4.8);
  hpl.add( mll[0], "h,black", "$m(ll)$ " + mHatRange1[0]);
  hpl.add( mll[1], "h,red", "$m(ll)$ " + mHatRange1[1]);
  hpl.add( mbbll[0], "h,blue", "$m(bbll)$ " + mHatRange1[0]);
  hpl.add( mbbll[1], "h,magenta", "$m(bbll)$ " + mHatRange1[1]);
  hpl.plot();

  // minimax mass of l + b combinations.
  hpl.frame("", "minimax mass value of possible $\\ell + b$ combinations ",
    "$m(\\ell^+/\\ell^-, b/\\overline{b})$",
    "d$\\sigma$/d$m$ (pb/GeV)", 6.4, 4.8);
  hpl.add( mlbopt[0], "h,black", "$m(\\ell b)$ minimax " + mHatRange1[0]);
  hpl.add( mlbopt[1], "h,red", "$m(\\ell b)$ minimax " + mHatRange1[1]);
  hpl.plot();

  // c_han.
  hpl.frame("", "Angular correlation $c_{han}$ in decays", "$c_{han}$",
    "d$\\sigma$/d$c_{han}$ (pb)", 6.4, 4.8);
  hpl.add( chant[0], "h,black", mHatRange1[0]);
  hpl.add( chant[1], "h,red", mHatRange1[1]);
  hpl.add( chant[2], "h,blue", mHatRange1[2]);
  hpl.plot();

  // p* momentum separation of t and tbar binned in mHat, also in log-y plot.
  hpl.frame("", "Momentum $p^*$ of $t$ and $\\overline{t}$", "$p^*$ (GeV)",
    "d$\\sigma$/d$p^*$ (pb/GeV)", 6.4, 4.8);
  for (int i = 0; i < 10; ++i)
    hpl.add( pStarBin[i], "h," + mBinCol2[i], mHatRange2[i]);
  hpl.plot();
  hpl.frame("", "Momentum $p^*$ of $t$ and $\\overline{t}$", "$p^*$ (GeV)",
    "d$\\sigma$/d$p^*$ (pb/GeV)", 6.4, 4.8);
  for (int i = 0; i < 10; ++i)
    hpl.add( pStarBin[i], "h," + mBinCol2[i], mHatRange2[i]);
  hpl.plot( 0., 100., 1e-5, 0.2, true);

  // phi angular separation of leptons binned in mHat, also in log-y plot.
  hpl.frame("", "Leptonic azimuthal $\\varphi$ separation",
   "$\\Delta\\varphi$", "d$\\sigma$/d$\\Delta\\varphi$ (pb)", 6.4, 4.8);
  for (int i = 0; i < 10; ++i)
    hpl.add( dphiBin[i], "h," + mBinCol2[i], mHatRange2[i]);
  hpl.plot();
  hpl.frame("", "Leptonic azimuthal $\\varphi$ separation",
   "$\\Delta\\varphi$", "d$\\sigma$/d$\\Delta\\varphi$ (pb)", 6.4, 4.8);
  for (int i = 0; i < 10; ++i)
    hpl.add( dphiBin[i], "h," + mBinCol2[i], mHatRange2[i]);
  hpl.plot(0, M_PI, 1e-3, 10., true);

  // c_hel angular variable of leptons binned in mHat, also in log-y plot.
  hpl.frame("", "Leptonic $c_{hel}$ correlation", "$c_{hel}$",
    "d$\\sigma$/d$c_{hel}$ (pb)", 6.4, 4.8);
  for (int i = 0; i < 10; ++i)
    hpl.add( chelBin[i], "h," + mBinCol2[i], mHatRange2[i]);
  hpl.plot();
  hpl.frame("", "Leptonic $c_{hel}$ correlation", "$c_{hel}$",
    "d$\\sigma$/d$c_{hel}$ (pb)", 6.4, 4.8);
  for (int i = 0; i < 10; ++i)
    hpl.add( chelBin[i], "h," + mBinCol2[i], mHatRange2[i]);
  hpl.plot(-1., 1., 1e-3, 6., true);
  }

  // Done.
  return 0;
}
