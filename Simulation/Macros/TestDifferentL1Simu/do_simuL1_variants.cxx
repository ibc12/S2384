// =====================================================================================================
// do_simuL1_variants.cxx
// -----------------------------------------------------------------------------------------------------
// Copy of Simulation/do_simuL1.cxx with switches to apply, ONE AT A TIME (or combined), the changes
// proposed in the review of the L1 simulation. With variant = "baseline" every switch is off and the
// physics is the same as do_simuL1.cxx (the only differences are an early stop of the track loops once
// the track has left the TPC, which never deposits charge, and the relative paths).
//
// Switches (comma separated in the "variant" argument):
//   portions    (1)  electrons of each 2 mm step spread over nSub points along the step (not all at its centre)
//   heavyE      (2)  heavy track generated with its real energy T4Lab (not with E(range = 3000 mm))
//   beamEmean   (3)  Ex reconstructed with the MEAN beam energy at RP.x, as Pipe2_Ex (not the true straggled one)
//   phiFix      (4)  phi cut applied to the phi of the generated track, same convention as MergerData::fPhiLight
//   polyaSeed   (5)  Polya generator seeded from gRandom (it was std::mt19937(0) in every job)
//   getTrigger  (6)  L1 multiplicity: threshold on the GET peak amplitude of each pad (1 us shaping) and not on
//                    the charge integrated over all the time buckets
//   voxThr      (7a) zero suppression: light voxels below 60 (calibrated units) are removed from the cluster
//   getReadout  (7b) light cluster built as in the data: one voxel per pad, q = GET peak amplitude, z = peak time
//                    (RebinZ bin), threshold 60, saturation 3700
//   noise       (8)  pad-to-pad gain map (5 %) + electronic noise (sigma 4 calibrated units) in the trigger
//   rangeStrag  (9a) longitudinal range straggling of the light particle (SRIM)
//   rpReco      (9b) RP reconstructed as the point of the beam line closest to the fitted light line (TL,
//                    RawTL and the rp.x cut use it)
//   thetaFit    (10) no 6 deg gaussian; multiple scattering along the track (Highland, per step) and theta
//                    reconstructed from the fitted line
//   pidRawTL1D  (11a) RawTL measured as in ActRoot (first -> last VISIBLE voxel of the light cluster), 1D cut
//   pidRawTL2D  (11b) official 2D cut (RawTL vs Qtot) with simulated Qtot (calibrated units)
//   eps60       (extra) original RawTL cut + |eps| < 60 deg (visible cluster)
//   pidTLvis    (11c) TLvis (first -> last visible voxel, mm) vs Qtot cuts per |eps| class (Charge Profile)
//   diffT       (extra) transverse diffusion sigma^2 = 0.006 d (report Sec. 11.8) instead of 0.06 sqrt(d)
//   rpx240      (extra) same rp.x cut (240 mm) for every state
//   beamCharge  (extra) charge of the beam track (entrance -> vertex) included in the L1 pad multiplicity
//   diffL       (extra) longitudinal diffusion sigma_L = sigma_T (it is 0 in do_simuL1.cxx); spreads the arrival
//               time of the electrons, so it lowers the GET amplitude of the pads (getTrigger / getReadout)
//   calibAmp    (extra) kCalib from the GET peak amplitude of the pads of the calibration track (as the gain
//               alignment of the data) instead of the integrated pad charge
// In the pid* variants the visible light cluster is built with the GET readout and "pad ownership": a pad
// whose (beam + heavy) charge is larger than the light charge belongs to the beam/heavy cluster, as with the
// one-voxel-per-pad readout of the data. Only the PID cut uses this cluster; TL, Ex and the other cuts are
// computed as in the baseline, so that only the effect of the cut is seen.
// =====================================================================================================
#ifndef triumf_all_variants_cxx
#define triumf_all_variants_cxx
#include "ActCluster.h"
#include "ActColors.h"
#include "ActCrossSection.h"
#include "ActCutsManager.h"
#include "ActDecayGenerator.h"
#include "ActKinematicGenerator.h"
#include "ActKinematics.h"
#include "ActLine.h"
#include "ActParticle.h"
#include "ActRunner.h"
#include "ActSRIM.h"
#include "ActSilData.h"
#include "ActSilSpecs.h"
#include "ActTPCParameters.h"
#include "ActUtils.h"

#include <random>

#include "TCanvas.h"
#include "TCutG.h"
#include "TEfficiency.h"
#include "TF1.h"
#include "TFile.h"
#include "TGenPhaseSpace.h"
#include "TGraphErrors.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TMath.h"
#include "TParameter.h"
#include "TPolyLine3D.h"
#include "TROOT.h"
#include "TRandom.h"
#include "TRandom3.h"
#include "TString.h"
#include "TSystem.h"
#include "TTree.h"

#include <Math/Random.h>
#include <cmath>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "../../../PostAnalysis/HistConfig.h"

using XYZPoint = ROOT::Math::XYZPoint;
using XYZVector = ROOT::Math::XYZVector;

// ============================================================
// Switches
// ============================================================
struct SimOpts
{
    bool portions {}, heavyE {}, beamEmean {}, phiFix {}, polyaSeed {}, getTrigger {}, voxThr {}, getReadout {},
        noise {}, rangeStrag {}, rpReco {}, thetaFit {}, pidRawTL1D {}, pidRawTL2D {}, pidTLvis {}, diffT {},
        rpx240 {}, beamCharge {}, eps60 {}, diffL {}, calibAmp {};
    bool Pid() const { return pidRawTL1D || pidRawTL2D || pidTLvis || eps60; }
    bool NeedFine() const { return getTrigger || getReadout || Pid(); }
    bool NeedBeamTrack() const { return beamCharge || Pid(); }
};
SimOpts gOpts;

SimOpts ParseOpts(const std::string& variant)
{
    SimOpts o;
    std::map<std::string, bool*> m {
        {"portions", &o.portions},     {"heavyE", &o.heavyE},         {"beamEmean", &o.beamEmean},
        {"phiFix", &o.phiFix},         {"polyaSeed", &o.polyaSeed},   {"getTrigger", &o.getTrigger},
        {"voxThr", &o.voxThr},         {"getReadout", &o.getReadout}, {"noise", &o.noise},
        {"rangeStrag", &o.rangeStrag}, {"rpReco", &o.rpReco},         {"thetaFit", &o.thetaFit},
        {"pidRawTL1D", &o.pidRawTL1D}, {"pidRawTL2D", &o.pidRawTL2D}, {"pidTLvis", &o.pidTLvis},
        {"diffT", &o.diffT},           {"rpx240", &o.rpx240},         {"beamCharge", &o.beamCharge}, {"eps60", &o.eps60},
        {"diffL", &o.diffL},           {"calibAmp", &o.calibAmp}};
    std::stringstream ss(variant);
    std::string tok;
    while(std::getline(ss, tok, ','))
    {
        if(tok == "baseline" || tok.empty())
            continue;
        if(tok == "all") // every physics change (not the extras rpx240 / beamCharge / pid variants)
        {
            for(auto* p : {&o.portions, &o.heavyE, &o.beamEmean, &o.phiFix, &o.polyaSeed, &o.getTrigger,
                           &o.getReadout, &o.noise, &o.rangeStrag, &o.rpReco, &o.thetaFit, &o.diffT})
                *p = true;
            continue;
        }
        auto it = m.find(tok);
        if(it == m.end())
            throw std::runtime_error("ParseOpts(): unknown switch " + tok);
        *it->second = true;
    }
    return o;
}

struct BeamOffset
{
    double offset;   // mm
    double fraction; // must sum to 1
};

using BeamOffsetMap = std::map<std::string, std::vector<BeamOffset>>;

// ============================================================
// Geometry
// ============================================================
constexpr double voxelSizeXY = 2.0;    // mm, pad size (X and Y)
constexpr double voxelSizeZ = 2.84032; // mm, time bin * drift velocity (Z)
ActRoot::TPCParameters tpc {"Actar"};  // TPC parameters
constexpr double Gmean = 3000.0;       // Mean gain
constexpr double theta = 0.7;          // Polya parameter
// constexpr double thresholdPadCharge = 5.4857e6; // that n electrons corresponds to 0.8789 pC
constexpr float thresholdPadCharge = 3e4; // that n electrons corresponds to 0.8789 pC
constexpr int yMinExclusionZone = 56;
constexpr int yMaxExclusionZone = 71;
constexpr int nPadsThresholdDefault =
    10; // Minimum number of pads outside the exclusion zone to consider an event valid
constexpr int nPadsThresholdPreBeforeL1 = 19; // Minimum number of pads outside the exclusion zone to consider an event
                                              // valid just for the 11Li runs before the L1 trigger change
constexpr int validationZone = 8; // Minimum distance from the last voxel to the TPC borders in mm (from detector.conf)
// Angular resolution (FWHM, deg): 3.5 for deuterons (and tritons), 6 for protons. See GetThetaResFWHM()
constexpr double thetaResFWHMDefault = 3.5;
constexpr double thetaResFWHMProton = 6.0;
// Cut in rp.x for the dp channel in mm (in the begining was 240.0). See GetRpXcut()
constexpr double rpXcutDefault = 240.0;
constexpr double rpXcut7Li_dpgs = 230.0;
constexpr std::pair<double, double> phiRangePositive {16., 160.};   // Range of positive phi in deg for the experiment
constexpr std::pair<double, double> phiRangeNegative {-160., -16.}; // Range of negative phi in deg for the experiment
using voxelKey = std::tuple<int, int, int>;                         // ix,iy,iz

// ============================================================
// [VARIANTS] constants of the GET chain (Macros/Charge Profile, ChargeProfileUtils.h)
// ============================================================
constexpr double kVDrift = 8.876;                // mm/us
constexpr double kTB = 0.080;                    // us, GET time bucket
constexpr double kTPeak = 1.0;                   // us, GET peaking time
constexpr double kDzFine = voxelSizeZ / 4.;      // mm, one time bucket (RebinZ = 4) = kVDrift * kTB
constexpr double kThrVoxel = 60.;                // calibrated units, zero suppression of a pad (data)
constexpr double kSatADC = 3700.;                // calibrated units, saturation (data)
constexpr double kNoiseSigma = 4.;               // calibrated units, electronic noise of a pad (ASSUMED: trigger threshold ~ 5 sigma)
constexpr double kPadGainSigma = 0.05;           // relative pad-to-pad gain spread after alignment (ASSUMED)
constexpr double kX0gas = 51.5 / 3.0e-4 * 10.;   // mm, radiation length of 95% D2 + 5% CF4 at 900 mbar
// Calibration: calibrated units per (electron x gain). Fixed so that the pad of the Bragg peak of a proton
// with R = 100 mm parallel to the pad plane at z = 110 mm gives ~3000 (as in the data, Charge Profile Sec. 6).
// Obtained with CalibrateGain.cxx (same deposition, gain and diffusion as here)
double kCalib = 1.0; // set in do_simuL1_variants() from CalibrateGain output
// The Bragg-pad calibration leaves the simulated (RawTL, Qtot) band of the protons a constant factor 1.20 below
// the centre of the official cut pid_p_l1_7Li (same factor at RawTL = 30-70). The global charge scale is
// therefore fixed to the PID band: kCalib = kCalib(Bragg) * kQScale
constexpr double kQScale = 1.20;
// Amplitude fluctuations of the data not in the simulation (Charge Profile Sec. 12 toy): 12 % pad to pad and
// 5 % track to track. Used only in the PID variants (Qtot)
constexpr double kPadAmpSpread = 0.12;
constexpr double kTrackAmpSpread = 0.05;
double gDiffT = 0.06; // mm / sqrt(mm)

// GET response h(t) = exp(-3x) sin(x) x^3, x = t/tau, peaking at kTPeak, sampled every kTB and normalised to
// a maximum of 1 over the continuous t (a point-like deposit of charge q gives a peak of ~q)
struct GETTable
{
    std::vector<double> h;
    int iPeak {};
    GETTable()
    {
        double xBest {}, yBest {-1};
        for(double x = 0.01; x < 5; x += 1e-5)
        {
            double y = std::exp(-3 * x) * std::sin(x) * x * x * x;
            if(y > yBest)
            {
                yBest = y;
                xBest = x;
            }
        }
        double tau = kTPeak / xBest;
        double best {-1};
        for(int k = 0; k * kTB < 8.; k++)
        {
            double x = k * kTB / tau;
            double v = std::exp(-3 * x) * std::sin(x) * x * x * x / yBest;
            if(x > TMath::Pi())
                v = 0; // single lobe (the tail is negligible)
            h.push_back(v);
            if(v > best)
            {
                best = v;
                iPeak = k;
            }
        }
    }
};
const GETTable& GetGET()
{
    static GETTable t;
    return t;
}

// Peak amplitude and peak position (fine z index) of a pad, from its charge per fine time bucket
std::pair<double, int> GETPeak(const std::map<int, double>& series)
{
    if(series.empty())
        return {0, 0};
    const auto& g = GetGET();
    int m0 = series.begin()->first;
    int m1 = series.rbegin()->first;
    int n1 = m1 + (int)g.h.size();
    std::vector<double> s(n1 - m0 + 1, 0.);
    for(const auto& [m, q] : series)
        for(size_t k = 0; k < g.h.size(); k++)
            s[m - m0 + k] += q * g.h[k];
    int best = 0;
    for(size_t i = 1; i < s.size(); i++)
        if(s[i] > s[best])
            best = i;
    return {s[best], m0 + best - g.iPeak};
}

std::pair<XYZPoint, XYZPoint> SampleVertex(double meanZ, double sigmaZ, TH3D* h, double lengthX)
{

    // X is always common for both manners
    double Xstart {0};
    double Xrp {gRandom->Uniform() * lengthX};
    // Y depends completely on the method of calculation
    double Ystart {-1};
    double Yrp {-1};
    // Z of beam at entrance
    double Zstart {gRandom->Gaus(meanZ, sigmaZ)};
    double Zrp {-1};
    // Ystart in this case is sampled from the histogram itself!
    double thetaXY {};
    double thetaXZ {};
    h->GetRandom3(Ystart, thetaXY, thetaXZ);
    // Mind that Y is not centred in the histogram value!
    // Rp values are computed as follows:
    Yrp = Ystart - Xrp * TMath::Tan(thetaXY * TMath::DegToRad());
    Zrp = Zstart - Xrp * TMath::Tan(thetaXZ * TMath::DegToRad());
    XYZPoint start {Xstart, Ystart, Zstart};
    XYZPoint vertex {Xrp, Yrp, Zrp};
    return {std::move(start), std::move(vertex)};
}

void ApplyNaN(double& e, double t = 0, const std::string& comment = "stopped")
{
    if(e <= t)
        e = std::nan(comment.c_str());
}

double GetThetaResFWHM(const std::string& light)
{
    if(light == "1H")
        return thetaResFWHMProton;
    return thetaResFWHMDefault;
}

double GetRpXcut(const std::string& beam, double ex)
{
    if(gOpts.rpx240) // [VAR rpx240]
        return rpXcutDefault;
    if(beam == "7Li" && ex == 0.0)
        return rpXcut7Li_dpgs;
    return rpXcutDefault;
}

void ApplyThetaRes(double& theta, double fwhm)
{
    double sigma {fwhm / 2.355}; // FWHM to sigma
    theta = gRandom->Gaus(theta, sigma * TMath::DegToRad());
}

double RandomizeBeamEnergy(double Tini, double sigma)
{
    return gRandom->Gaus(Tini, sigma);
}

// ============================================================
// Polya
// ============================================================
std::mt19937& PolyaGen()
{
    static thread_local std::mt19937 gen(0); // as in do_simuL1.cxx: same seed in every job
    return gen;
}

double PolyaGamma(double k, double beta)
{
    static thread_local std::gamma_distribution<double> gamma;
    static thread_local double last_k = -1.0;
    static thread_local double last_beta = -1.0;
    if(k != last_k || beta != last_beta)
    {
        gamma = std::gamma_distribution<double>(k, beta);
        last_k = k;
        last_beta = beta;
    }
    return gamma(PolyaGen());
}

bool GetXS(const std::string& target, const std::string& light, const std::string& beam, double Ex,
           ActSim::CrossSection* xs)
{
    bool isThereXS {};
    if(target == "2H" && light == "1H" && beam == "7Li")
    {
        if(Ex == 0.)
        {
            isThereXS = true;
            TString data_to_read {TString::Format("../../Inputs/xs/%s/dp/gs_ADWA.dat", beam.c_str())};
            xs->ReadFile(data_to_read.Data());
            std::cout << "Total xs: " << xs->GetTotalXSmbarn() << std::endl;
        }
        else if(Ex == 0.981)
        {
            isThereXS = true;
            TString data_to_read {TString::Format("../../Inputs/xs/%s/dp/g1_ADWA.dat", beam.c_str())};
            xs->ReadFile(data_to_read.Data());
            std::cout << "Total xs: " << xs->GetTotalXSmbarn() << std::endl;
        }
    }
    else if(target == "2H" && light == "2H" && beam == "7Li" && Ex == 0.)
    {
        isThereXS = true;
        xs->ReadFile(TString::Format("../../Inputs/xs/%s/dd/elastic_DA1pcorr.dat", beam.c_str()).Data());
    }
    return isThereXS;
}

// ============================================================
// Add charge to voxel map
// ============================================================
void AddChargeToVoxel(const voxelKey& key, double charge, std::map<voxelKey, ActRoot::Voxel>& voxelMap)
{
    auto [it, inserted] = voxelMap.try_emplace(key);
    if(inserted)
    {
        ActRoot::Voxel v;
        v.SetPosition(
            ActRoot::Voxel::XYZPointF {float(std::get<0>(key)), float(std::get<1>(key)), float(std::get<2>(key))});
        v.SetCharge(charge);
        it->second = v;
    }
    else
    {
        it->second.SetCharge(it->second.GetCharge() + charge);
    }
}

// fine map: (ix, iy, izFine) -> charge, izFine in units of one GET time bucket (kDzFine)
using FineMap = std::map<voxelKey, double>;

// ============================================================
// Divide segment -> electrons -> voxels
// [VAR portions]: portion i is placed at center + dir * ((i + 0.5) / nPortions - 0.5) * step
// [VAR fine]: if fineMap != nullptr the Polya is applied per fine voxel (time bucket) and the charge is added to
//             both maps (Gamma additivity: same distribution of the coarse-voxel charge)
// ============================================================
void DivideSegmentInPortions(double eLoss, int nPortions, const XYZPoint& center,
                             std::map<voxelKey, ActRoot::Voxel>& voxelMap, std::vector<XYZPoint>& electrons,
                             ActRoot::TPCParameters& tpc, const XYZVector& dir = {}, double step = 0,
                             FineMap* fineMap = nullptr)
{
    if(eLoss <= 0 || nPortions <= 0)
        return;

    const double W = 36.4 * 0.95 + 34.3 * 0.05; // eV / electron in 95% D2 + 5% CF4
    const double diffT = gDiffT;                // mm / sqrt(mm)
    const double diffL = gOpts.diffL ? diffT : 0; // mm / sqrt(mm) [VAR diffL]; 0 in do_simuL1.cxx

    double h = center.Z();
    if(h <= 0)
        return;

    const double difXmax = tpc.X() + 20;
    const double difYmax = tpc.Y() + 20;
    if(center.X() < -20 || center.X() > difXmax || center.Y() < -20 || center.Y() > difYmax)
        return;

    double portionE = eLoss / nPortions; // MeV
    double meanNe = portionE * 1e6 / W;

    for(int i = 0; i < nPortions; i++)
    {
        XYZPoint c {center};
        if(gOpts.portions && step > 0)
            c = center + dir * (((i + 0.5) / nPortions - 0.5) * step);
        double sigmaT = diffT * std::sqrt(std::max(c.Z(), 0.));
        double sigmaL = diffL * std::sqrt(std::max(c.Z(), 0.));

        int nElectrons = gRandom->Poisson(meanNe);
        if(nElectrons <= 0)
            continue;

        std::map<voxelKey, int> electronsPerVoxel;
        for(int e = 0; e < nElectrons; e++)
        {
            double x = gRandom->Gaus(c.X(), sigmaT);
            double y = gRandom->Gaus(c.Y(), sigmaT);
            double z = gRandom->Gaus(c.Z(), sigmaL);

            int ix = int(std::floor(x / voxelSizeXY));
            int iy = int(std::floor(y / voxelSizeXY));
            int iz = fineMap ? int(std::floor(z / kDzFine)) : int(std::floor(z / voxelSizeZ));

            if(ix < 0 || ix >= int(tpc.X() / voxelSizeXY) || iy < 0 || iy >= int(tpc.Y() / voxelSizeXY) || iz < 0)
                continue;

            voxelKey key {ix, iy, iz};
            electronsPerVoxel[key]++;
        }

        for(auto& [key, nElec] : electronsPerVoxel)
        {
            double k = nElec * (theta + 1.0);
            double beta = Gmean / (theta + 1.0);
            double totalGain = PolyaGamma(k, beta);
            if(fineMap)
            {
                (*fineMap)[key] += totalGain;
                voxelKey coarse {std::get<0>(key), std::get<1>(key), std::get<2>(key) / 4}; // RebinZ = 4
                AddChargeToVoxel(coarse, totalGain, voxelMap);
            }
            else
                AddChargeToVoxel(key, totalGain, voxelMap);
        }
    }
}

// Track is out of the region where it can deposit charge (convex region: a straight track never comes back)
bool IsOutOfDepositRegion(const XYZPoint& c, const ActRoot::TPCParameters& tpc)
{
    return c.X() < -20 || c.X() > tpc.X() + 20 || c.Y() < -20 || c.Y() > tpc.Y() + 20 || c.Z() <= 0 || c.Z() > 256;
}

// Highland multiple-scattering kick of dir after a step (thetaFit variant)
void MSKick(XYZVector& dir, double T, double mass, double step, double corr)
{
    double pc = std::sqrt(T * T + 2 * T * mass);
    double beta = pc / (T + mass);
    double theta0 = 13.6 / (beta * pc) * std::sqrt(step / kX0gas) * corr;
    XYZVector u = dir.Unit();
    XYZVector e1 = std::abs(u.X()) < 0.9 ? u.Cross(XYZVector {1, 0, 0}).Unit() : u.Cross(XYZVector {0, 1, 0}).Unit();
    XYZVector e2 = u.Cross(e1).Unit();
    dir = (u + gRandom->Gaus(0, theta0) * e1 + gRandom->Gaus(0, theta0) * e2).Unit();
}

// ============================================================
// Divide track using SRIM (range based: particle that stops)
// ============================================================
void DivideTrackInSegments(ActPhysics::SRIM* srim, double range, const XYZVector& dirIn, const XYZPoint& rp,
                           double step, int nSub, std::map<voxelKey, ActRoot::Voxel>& voxelMap,
                           std::vector<XYZPoint>& electrons, ActRoot::TPCParameters& tpc,
                           std::string particleType = "heavy", FineMap* fineMap = nullptr, double msMass = -1)
{
    XYZVector dir = dirIn.Unit();
    double E = srim->EvalInverse(particleType, range);
    XYZPoint pos {rp};
    double msCorr {1};
    if(msMass > 0)
        msCorr = 1 + 0.038 * std::log(range / kX0gas);

    for(double r = 0; r < range; r += step)
    {
        double Epost = srim->Slow(particleType, E, step);
        double eLoss = E - Epost;
        double Emid = 0.5 * (E + Epost);
        E = Epost;

        XYZPoint center = pos + dir * (0.5 * step);
        XYZVector dirSeg {dir};
        pos = pos + dir * step;
        if(msMass > 0 && E > 0)
            MSKick(dir, Emid, msMass, step, msCorr);

        // straight track out of the region where charge can be collected: it never comes back (no deposit is lost)
        if(msMass < 0 && IsOutOfDepositRegion(center, tpc))
            break;
        if(eLoss <= 0)
            continue;
        if(center.Z() <= 0 || center.Z() > 256)
            continue;

        DivideSegmentInPortions(eLoss, nSub, center, voxelMap, electrons, tpc, dirSeg, step, fineMap);
    }
}

// Energy based: particle with kinetic energy E0 that travels at most maxLen (beam, heavy)
void DepositTrackE(ActPhysics::SRIM* srim, const std::string& key, double E0, double maxLen, const XYZVector& dirIn,
                   const XYZPoint& start, double step, int nSub, std::map<voxelKey, ActRoot::Voxel>& voxelMap,
                   ActRoot::TPCParameters& tpc, FineMap* fineMap = nullptr)
{
    std::vector<XYZPoint> dummy;
    XYZVector dir = dirIn.Unit();
    double E = E0;
    for(double r = 0; r < maxLen && E > 0; r += step)
    {
        double s = std::min(step, maxLen - r);
        double Epost = srim->Slow(key, E, s);
        double eLoss = E - Epost;
        E = Epost;
        XYZPoint center = start + dir * (r + 0.5 * s);
        if(IsOutOfDepositRegion(center, tpc))
            break;
        if(eLoss <= 0)
            continue;
        DivideSegmentInPortions(eLoss, nSub, center, voxelMap, dummy, tpc, dir, s, fineMap);
    }
}

// ============================================================
// Count pads outside exclusion zone
// [VAR getTrigger] value of a pad = GET peak amplitude of (light + heavy [+ beam]) instead of integrated charge
// [VAR noise]      value *= gain(pad); value += Gaus(0, noise)
// [VAR beamCharge] the beam charge is added to the "heavy" side
// ============================================================
double PadGainFactor(int ix, int iy)
{
    static std::map<std::pair<int, int>, double> map;
    static TRandom3 rng(12345); // fixed map, same in every job
    auto it = map.find({ix, iy});
    if(it != map.end())
        return it->second;
    // deterministic in (ix, iy): seed per pad
    rng.SetSeed(1000003 * (ix + 1) + iy + 7);
    double g = std::max(0.5, rng.Gaus(1, kPadGainSigma));
    map[{ix, iy}] = g;
    return g;
}

std::pair<int, int> PadsOutExclusionZone(const std::map<voxelKey, ActRoot::Voxel>& voxelMapLight,
                                         const std::map<voxelKey, ActRoot::Voxel>& voxelMapHeavy,
                                         float thresholdCharge = 0,
                                         const std::map<voxelKey, ActRoot::Voxel>* voxelMapBeam = nullptr,
                                         const std::vector<const FineMap*>& fineMaps = {})
{
    std::map<std::pair<int, int>, std::pair<double, double>> padCharge;

    auto accumulate = [&](const std::map<voxelKey, ActRoot::Voxel>& voxelMap, bool isLight)
    {
        for(const auto& [key, v] : voxelMap)
        {
            int ix = std::get<0>(key);
            int iy = std::get<1>(key);
            if(iy < yMinExclusionZone || iy > yMaxExclusionZone)
            {
                auto& q = padCharge[{ix, iy}];
                (isLight ? q.first : q.second) += v.GetCharge();
            }
        }
    };

    accumulate(voxelMapLight, true);
    accumulate(voxelMapHeavy, false);
    if(voxelMapBeam)
        accumulate(*voxelMapBeam, false);

    // GET amplitude per pad from the fine maps (all particles together)
    std::map<std::pair<int, int>, std::map<int, double>> series;
    if(gOpts.getTrigger)
        for(const auto* fm : fineMaps)
            for(const auto& [key, q] : *fm)
            {
                int iy = std::get<1>(key);
                if(iy < yMinExclusionZone || iy > yMaxExclusionZone)
                    series[{std::get<0>(key), iy}][std::get<2>(key)] += q;
            }

    int nLight = 0;
    int nHeavy = 0;
    for(const auto& [pad, q] : padCharge)
    {
        double value = q.first + q.second;
        if(gOpts.getTrigger)
            value = GETPeak(series[pad]).first;
        if(gOpts.noise)
            value = value * PadGainFactor(pad.first, pad.second) + gRandom->Gaus(0, kNoiseSigma / kCalib);
        if(value > thresholdCharge)
        {
            if(q.first >= q.second)
                nLight++;
            else
                nHeavy++;
        }
    }
    // [VAR noise] pads without any charge can also fire on noise
    if(gOpts.noise)
    {
        int nPadsOut = int(tpc.X() / voxelSizeXY) * (int(tpc.Y() / voxelSizeXY) - (yMaxExclusionZone - yMinExclusionZone + 1));
        int nEmpty = nPadsOut - (int)padCharge.size();
        double pFire = 0.5 * TMath::Erfc(thresholdCharge * kCalib / kNoiseSigma / std::sqrt(2.));
        if(nEmpty > 0 && pFire > 0)
            nHeavy += gRandom->Binomial(nEmpty, pFire);
    }
    return {nLight, nHeavy};
}

bool IsLastVoxelFarFromBorders(const ActRoot::Voxel::XYZPointF& lastPoint, const ActRoot::TPCParameters& tpc)
{
    return (lastPoint.X() > validationZone && lastPoint.X() < tpc.X() - validationZone &&
            lastPoint.Y() > validationZone && lastPoint.Y() < tpc.Y() - validationZone);
}

struct ZMargins
{
    double pad {};     // mm from the pad plane (z = 0)
    double cathode {}; // mm from the cathode (z = tpc.Z())
};

ZMargins GetZMargins(int runMin, int runMax, double nSigma = 3.0,
                     const std::string& file = "../../../Macros/L1PID/Outputs/zDrift_cut_perRun.dat")
{
    std::ifstream fin(file);
    if(!fin.is_open())
        throw std::runtime_error("Could not open " + file);
    std::string line;
    double sumS {}, sumE {};
    int n {};
    while(std::getline(fin, line))
    {
        if(line.empty() || line[0] == '#')
            continue;
        std::istringstream iss(line);
        int run;
        double meanS, sigmaS, meanE, sigmaE;
        if(!(iss >> run >> meanS >> sigmaS >> meanE >> sigmaE))
            continue;
        if(run < runMin || run > runMax)
            continue;
        sumS += sigmaS;
        sumE += sigmaE;
        n++;
    }
    if(n == 0)
        throw std::runtime_error("No runs in range in " + file);
    ZMargins m {nSigma * sumS / n, nSigma * sumE / n};
    return m;
}

std::pair<int, int> GetZRunRange(const std::string& beam, const std::string& periodLabel)
{
    if(beam == "7Li")
        return {66, 82};
    if(periodLabel == "pre")
        return {19, 65};
    return {95, 122};
}

using PointF = ActRoot::Voxel::XYZPointF;

PointF VoxelCentrePad(const PointF& p)
{
    return PointF(p.X() + 0.5f, p.Y() + 0.5f, p.Z() + 0.5f);
}

PointF VoxelToMM(const PointF& p)
{
    return PointF(float((p.X() + 0.5) * voxelSizeXY), float((p.Y() + 0.5) * voxelSizeXY),
                  float((p.Z() + 0.5) * voxelSizeZ));
}

double ComputeRawTL(ActRoot::Cluster& cluster, const PointF& rpPad)
{
    const auto& vox = cluster.GetVoxels();
    if(vox.empty())
        return -1.;
    auto line = cluster.GetLine();
    auto end = VoxelCentrePad(vox.back().GetPosition());
    return (line.ProjectionPointOnLine(rpPad) - line.ProjectionPointOnLine(end)).R();
}

double ComputeTL(ActRoot::Cluster& cluster, const PointF& rp)
{
    const auto& vox = cluster.GetVoxels();
    if(vox.empty())
        return -1.;
    auto line = cluster.GetLine();
    line.Scale(voxelSizeXY, voxelSizeZ);
    auto end = VoxelToMM(vox.back().GetPosition());
    return (line.ProjectionPointOnLine(rp) - line.ProjectionPointOnLine(end)).R();
}

// Fitted direction (mm), oriented from the vertex to the end of the track
XYZVector FittedDirMM(ActRoot::Cluster& cluster, const XYZPoint& vertex)
{
    auto line = cluster.GetLine();
    line.Scale(voxelSizeXY, voxelSizeZ);
    XYZVector dir {line.GetDirection()};
    auto end = VoxelToMM(cluster.GetVoxels().back().GetPosition());
    XYZVector toEnd {end.X() - vertex.X(), end.Y() - vertex.Y(), end.Z() - vertex.Z()};
    if(dir.Dot(toEnd) < 0)
        dir = -dir;
    return dir.Unit();
}

double ComputeThetaFitted(ActRoot::Cluster& cluster, const XYZPoint& vertex, const XYZVector& beamDir)
{
    const auto& vox = cluster.GetVoxels();
    if(vox.empty())
        return std::nan("");
    return std::acos(beamDir.Unit().Dot(FittedDirMM(cluster, vertex)));
}

// [VAR rpReco] point of the beam line (S + s b) closest to the fitted light line (mm)
XYZPoint ReconstructRP(ActRoot::Cluster& cluster, const XYZPoint& start, const XYZVector& beamDir,
                       const XYZPoint& fallback)
{
    auto line = cluster.GetLine();
    line.Scale(voxelSizeXY, voxelSizeZ);
    XYZPoint P {line.GetPoint().X(), line.GetPoint().Y(), line.GetPoint().Z()};
    XYZVector u {line.GetDirection().X(), line.GetDirection().Y(), line.GetDirection().Z()};
    XYZVector b {beamDir.Unit()};
    u = u.Unit();
    XYZVector w0 {start - P};
    double a = b.Dot(b), bb = b.Dot(u), c = u.Dot(u), d = b.Dot(w0), e = u.Dot(w0);
    double den = a * c - bb * bb;
    if(std::abs(den) < 1e-6)
        return fallback;
    double s = (bb * e - c * d) / den;
    return start + s * b;
}

// Data-like readout of the light particle: one voxel per pad, q = GET peak amplitude (calibrated units,
// saturated), z = RebinZ bin of the peak time; pads below kThrVoxel are dropped.
// If otherCharge != nullptr, pads where (beam + heavy) integrated charge > light charge are dropped (owned by
// the beam / heavy cluster).
std::vector<ActRoot::Voxel> ReadoutLight(const FineMap& fineLight,
                                         const std::map<std::pair<int, int>, double>* otherCharge = nullptr,
                                         double trackFactor = 1, double padSpread = 0)
{
    std::map<std::pair<int, int>, std::map<int, double>> series;
    std::map<std::pair<int, int>, double> lightQ;
    for(const auto& [key, q] : fineLight)
    {
        series[{std::get<0>(key), std::get<1>(key)}][std::get<2>(key)] += q;
        lightQ[{std::get<0>(key), std::get<1>(key)}] += q;
    }
    std::vector<ActRoot::Voxel> out;
    for(auto& [pad, s] : series)
    {
        if(otherCharge)
        {
            auto it = otherCharge->find(pad);
            if(it != otherCharge->end() && it->second > lightQ[pad])
                continue;
        }
        auto [amp, izFine] = GETPeak(s);
        double f = trackFactor;
        if(padSpread > 0)
            f *= std::max(0., gRandom->Gaus(1, padSpread));
        double A = std::min(amp * kCalib * f, kSatADC);
        if(A < kThrVoxel)
            continue;
        ActRoot::Voxel v;
        int iz = (int)std::floor(izFine / 4.);
        v.SetPosition(ActRoot::Voxel::XYZPointF {float(pad.first), float(pad.second), float(iz)});
        v.SetCharge(A);
        out.push_back(v);
    }
    return out;
}

// ============================================================
// Calibration of kCalib: parallel proton, R = 100 mm, z = 110 mm -> mean of the max pad charge = 3000
// ============================================================
// The calibration of the data (gain alignment) is ONE scale fixed with the Bragg peak of a proton, whatever the
// reaction channel: the calibration track is always a proton (table "calibP"), also in (d,d) where "light" is 2H
double CalibrateGain(ActPhysics::SRIM* srim, int n = 200)
{
    if(!srim->CheckKeyIsStored("calibP"))
        srim->ReadTable("calibP", "../../../Calibrations/SRIM/1H_900mb_CF4_95-5.txt");
    bool oldPortions = gOpts.portions;
    gOpts.portions = true; // smooth deposition for the calibration
    double sumMax {};
    std::vector<XYZPoint> dummy;
    for(int i = 0; i < n; i++)
    {
        std::map<voxelKey, ActRoot::Voxel> vm;
        double az = gRandom->Uniform(0, TMath::TwoPi());
        XYZVector dir {std::cos(az), std::sin(az), 0};
        XYZPoint rp {128 + gRandom->Uniform(0, 2), 128 + gRandom->Uniform(0, 2), 110};
        FineMap fm;
        DivideTrackInSegments(srim, 100, dir, rp, 2.0, 5, vm, dummy, tpc, "calibP", gOpts.calibAmp ? &fm : nullptr);
        std::map<std::pair<int, int>, double> pad;
        if(gOpts.calibAmp) // [VAR calibAmp]: GET peak amplitude of each pad
        {
            std::map<std::pair<int, int>, std::map<int, double>> series;
            for(auto& [k, q] : fm)
                series[{std::get<0>(k), std::get<1>(k)}][std::get<2>(k)] += q;
            for(auto& [p, sr] : series)
                pad[p] = GETPeak(sr).first;
        }
        else
            for(auto& [k, v] : vm)
                pad[{std::get<0>(k), std::get<1>(k)}] += v.GetCharge();
        double mx {};
        for(auto& [p, q] : pad)
            mx = std::max(mx, q);
        sumMax += mx;
    }
    gOpts.portions = oldPortions;
    return 3000. / (sumMax / n);
}

void do_simuL1_variants(const std::string& beam, const std::string& target, const std::string& light,
                        const std::string& heavy, int neutronPS, int protonPS, double Tbeam, double Ex, bool inspect,
                        const std::string& outFileName, const std::string& variant = "baseline",
                        double niterArg = -1)
{
    gOpts = ParseOpts(variant);
    if(gOpts.diffT)
        gDiffT = std::sqrt(0.006); // sigma_T^2 = 0.006 d (Charge Profile Sec. 11.8)
    if(!inspect)
        gROOT->SetBatch(true);
    bool isPS {(neutronPS > 0) || (protonPS > 0)};
    const int niter {static_cast<int>(niterArg > 0 ? niterArg : (inspect ? 1e5 : (isPS ? 8e5 : 2e6)))};
    gRandom->SetSeed(0);
    if(gOpts.polyaSeed) // [VAR polyaSeed]
        PolyaGen().seed(gRandom->Integer(4294967295u));
    std::cout << BOLDCYAN << "Variant: " << variant << "  niter = " << niter << RESET << '\n';
    const double thetaResFWHM {GetThetaResFWHM(light)};
    const double rpXcut {GetRpXcut(beam, Ex)};
    std::cout << "rp.x cut = " << rpXcut << " mm\n";
    ActSim::Runner runner(nullptr, nullptr, gRandom, 0);
    ActRoot::TPCParameters tpc {"Actar"};
    struct EmittanceEntry
    {
        TH3D* hist {};
        double fraction {};
        int nPadsThreshold {nPadsThresholdDefault};
        ZMargins zMargins {};
    };
    std::vector<EmittanceEntry> emittances;
    if(beam != "7Li")
        throw std::runtime_error("do_simuL1_variants: only the 7Li beam is implemented in this test copy");
    {
        auto f = std::make_unique<TFile>(("../../../Macros/Emittance/Outputs/histos" + beam + ".root").c_str());
        auto* h = f->Get<TH3D>("h3d");
        if(!h)
            throw std::runtime_error("Could not load beam emittance histogram for 7Li");
        h->SetDirectory(nullptr);
        const auto [rmin, rmax] = GetZRunRange(beam, "");
        int nPadsThr = nPadsThresholdDefault; // env NPADS_THR overrides the L1 pad multiplicity (trigger turn-on study)
        if(const char* e = std::getenv("NPADS_THR"))
            nPadsThr = std::atoi(e);
        std::cout << "L1 pad multiplicity threshold: " << nPadsThr << '\n';
        emittances.push_back({h, 1.0, nPadsThr, GetZMargins(rmin, rmax)});
    }

    const double zMeanEntrance {110};
    const double zVertexSigma {0.81};

    std::string light_name {};
    if(light == "1H")
        light_name = "p";
    else if(light == "2H")
        light_name = "d";
    else if(light == "3H")
        light_name = "t";
    ActRoot::CutsManager<std::string> cuts;
    const std::string cut_type {"l1"};
    const std::string lightCutName {light + cut_type};
    std::pair<double, double> rawTLCut {0., 1e9};
    cuts.ReadCut(lightCutName, TString::Format("../../../PostAnalysis/Cuts/pid_%s_%s_%s.root", light_name.c_str(),
                                               cut_type.c_str(), beam.c_str())
                                   .Data());
    if(cuts.GetCut(lightCutName))
        rawTLCut = cuts.GetXRange(lightCutName);
    // [VAR pidTLvis] TLvis cuts per |eps| class (Macros/Charge Profile/Cuts/TLvis/tlvis_p_eps<i>.root)
    const std::vector<double> epsEdges {0, 20, 40, 50, 60};
    std::vector<TCutG*> tlvisCuts;
    if(gOpts.pidTLvis)
        for(int i = 0; i < 4; i++)
        {
            TFile f(TString::Format("../../../Macros/Charge Profile/Cuts/TLvis/tlvis_p_eps%d.root", i));
            auto* c = f.Get<TCutG>("CUTG");
            if(!c)
                throw std::runtime_error("Could not read TLvis cut " + std::to_string(i));
            tlvisCuts.push_back((TCutG*)c->Clone());
        }

    const double sigmaPercentBeam {0.0019};
    bool RestOfBeamLine {true};
    bool exResolution {true};

    auto* srim {new ActPhysics::SRIM};
    std::string path {"../../../Calibrations/SRIM/"};
    std::string gas {"900mb_CF4_95-5"};
    std::string Mylar {"Mylar"};
    srim->ReadTable("beam", path + beam + "_" + gas + ".txt");
    srim->ReadTable("beamMylar", path + beam + "_" + Mylar + ".txt");
    srim->ReadTable("light", path + light + "_" + gas + ".txt");
    srim->ReadTable("heavy", path + heavy + "_" + gas + ".txt");

    // Calibration of the charge units (needed by every variant that uses calibrated units)
    if(gOpts.NeedFine() || gOpts.voxThr || gOpts.noise)
    {
        auto seedState = gRandom->GetSeed();
        (void)seedState;
        int nCalib {200}; // env CALIB_N: more calibration tracks -> less run-to-run spread of kCalib (diffL study)
        if(const char* e = std::getenv("CALIB_N"))
            nCalib = std::atoi(e);
        kCalib = CalibrateGain(srim, nCalib) * kQScale;
        std::cout << BOLDYELLOW << "kCalib = " << kCalib << " units / (e x gain); trigger threshold "
                  << thresholdPadCharge << " e  = " << thresholdPadCharge * kCalib << " units" << RESET << '\n';
    }

    auto* kinTheo {new ActPhysics::Kinematics {beam, target, light, heavy, Tbeam, Ex}};
    auto* kin {new ActPhysics::Kinematics {beam, target, light, heavy, Tbeam, Ex}};
    auto* kinGen {new ActSim::KinematicGenerator {beam, target, light, heavy, protonPS, neutronPS}};
    // [VAR beamEmean] kinematics for the reconstruction with the mean beam energy, as Pipe2_Ex
    auto* kinRec {new ActPhysics::Kinematics {beam, target, light, heavy, Tbeam, Ex}};
    double EbeamEntranceMean {srim->Slow("beamMylar", Tbeam, 0.0168)};
    EbeamEntranceMean = srim->Slow("beam", EbeamEntranceMean, 60);
    const double lightMass {kin->GetMass(3)};

    auto* xs {new ActSim::CrossSection()};
    bool isThereXS {};
    if(neutronPS == 0 && protonPS == 0)
        isThereXS = GetXS(target, light, beam, Ex, xs);
    double alpha {1.};
    double NLi7 {2.08039e8};
    double Nd {4.6688e19 * 25.6 * 0.8877};
    if(isThereXS)
        alpha = (NLi7 * Nd * xs->GetTotalXScm2()) / niter;

    auto hKin {HistConfig::KinEl.GetHistogram()};
    auto hTheta3CM {HistConfig::ThetaCM.GetHistogram()};
    auto hThetaCMAll {HistConfig::ThetaCM.GetHistogram()};
    hThetaCMAll->SetTitle("Theta3CM all;#theta_{CM} [#circ];Counts");
    auto hThetaLabAll {HistConfig::ThetaCM.GetHistogram()};
    hThetaLabAll->SetTitle("Theta3Lab all;#theta_{Lab} [#circ];Counts");
    auto hTheta3Lab {HistConfig::ThetaCM.GetHistogram()};
    hTheta3Lab->SetTitle("Theta3Lab;#theta_{Lab} [#circ];Counts");
    auto hPhiAll {HistConfig::PhiCM.GetHistogram()};
    auto hEx {HistConfig::Ex.GetHistogram()};
    auto hKinRec {HistConfig::Kin.GetHistogram()};
    auto hRP_X {HistConfig::RPx.GetHistogram()};
    auto hRP {HistConfig::RP.GetHistogram()};
    auto hPads {new TH1D("hPads", "Number of pads hit out of exclusion zone;Pads;Counts", 60, 0, 60)};
    auto hRawTL {new TH1D("hRawTL", "RawTL (pad units);RawTL [pad units];Counts", 300, 0, 150)};
    // Cut-flow counters: generated, L1 geometric, phi, pads, rp.x, borders, z, TL ok, PID
    auto hFlow {new TH1D("hFlow", "Cut flow;;Events", 10, 0, 10)};
    // PID planes before the PID cut (all events that reach the cut)
    auto hPIDraw {new TH2D("hPIDraw", "PID;RawTL_{vis} [pad units];Q_{tot} [au]", 200, 0, 120, 400, 0, 3e5)};
    auto hPIDvis {new TH2D("hPIDvis", "PID;TL_{vis} [mm];Q_{tot} [au]", 300, 0, 200, 400, 0, 3e5)};
    auto hSFirst {new TH2D("hSFirst", "s_{first};|#epsilon| [#circ];s_{first} [mm]", 18, 0, 90, 100, 0, 50)};

    auto outFile {new TFile(outFileName.c_str(), inspect ? "read" : "recreate")};
    auto* outTree {new TTree("SimulationTTree", "A TTree containing only our Eex obtained by simulation")};
    if(inspect)
        outTree->SetDirectory(nullptr);
    double theta3CM_tree {}, Eex_tree {}, TL_tree {}, RawTL_tree {}, LastPosX_tree {}, LastPosY_tree {},
        LastPosZ_tree {}, vertexX_tree {}, vertexY_tree {}, nPadsOut_tree {}, nPadsOutLight_tree {},
        nPadsOutHeavy_tree {}, EVertex_tree {}, theta3Lab_tree {}, phi3CM_tree {}, weight_tree {}, theta4Lab_tree {},
        phi4Lab_tree {}, theta3CMBefore_tree {}, theta3LabTrue_tree {}, rpXrec_tree {}, Qtot_tree {-1},
        RawTLvis_tree {-1}, TLvis_tree {-1}, eps_tree {-1}, phiLab_tree {};
    outTree->Branch("theta3CM", &theta3CM_tree);
    outTree->Branch("theta3CMBefore", &theta3CMBefore_tree);
    outTree->Branch("Eex", &Eex_tree);
    outTree->Branch("TL", &TL_tree);
    outTree->Branch("RawTL", &RawTL_tree);
    outTree->Branch("LastPosX", &LastPosX_tree);
    outTree->Branch("LastPosY", &LastPosY_tree);
    outTree->Branch("LastPosZ", &LastPosZ_tree);
    outTree->Branch("vertexX", &vertexX_tree);
    outTree->Branch("vertexY", &vertexY_tree);
    outTree->Branch("rpXrec", &rpXrec_tree);
    outTree->Branch("nPads", &nPadsOut_tree);
    outTree->Branch("nPadsLight", &nPadsOutLight_tree);
    outTree->Branch("nPadsHeavy", &nPadsOutHeavy_tree);
    outTree->Branch("EVertex", &EVertex_tree);
    outTree->Branch("theta3Lab", &theta3Lab_tree);
    outTree->Branch("theta3LabTrue", &theta3LabTrue_tree);
    outTree->Branch("phi3CM", &phi3CM_tree);
    outTree->Branch("phiLab", &phiLab_tree);
    outTree->Branch("weight", &weight_tree);
    outTree->Branch("theta4Lab", &theta4Lab_tree);
    outTree->Branch("phi4Lab", &phi4Lab_tree);
    outTree->Branch("Qtot", &Qtot_tree);
    outTree->Branch("RawTLvis", &RawTLvis_tree);
    outTree->Branch("TLvis", &TLvis_tree);
    outTree->Branch("eps", &eps_tree);

    std::cout << BOLDMAGENTA << "Running for Ex = " << Ex << " MeV" << RESET << '\n';
    std::cout << BOLDGREEN;
    const int percentPrint {5};
    int step {niter / (100 / percentPrint)};
    int nextPrint {step};
    int percent {};
    int nBadTL {};
    int nZCut {};
    for(int it = 0; it < niter; it++)
    {
        if(it >= nextPrint)
        {
            percent = 100 * (it + 1) / niter;
            std::cout << "\r" << std::string((int)(percent / percentPrint), '|') << percent << "%";
            std::cout.flush();
            nextPrint += step;
        }
        const EmittanceEntry& em = emittances.front();
        auto [start, vertex] {SampleVertex(zMeanEntrance, zVertexSigma, em.hist, tpc.X())};
        auto distToVertex {(vertex - start).R()};

        double randEx = Ex;
        auto TbeamRand = RandomizeBeamEnergy(Tbeam, sigmaPercentBeam * Tbeam);
        if(RestOfBeamLine)
        {
            TbeamRand = srim->SlowWithStraggling("beamMylar", TbeamRand, 0.0168);
            TbeamRand = srim->SlowWithStraggling("beam", TbeamRand, 60);
        }
        auto TbeamCorr {srim->SlowWithStraggling("beam", TbeamRand, distToVertex)};
        double T3Lab {}, T4Lab {}, theta3Lab {}, theta3LabSampled {}, phi3Lab {}, theta4Lab {}, phi4Lab {},
            theta3CM {}, phi3CM {}, phi3CMdeg {}, theta3CMBefore {-1}, weight {1.};
        if(isThereXS)
        {
            auto beamThreshold {ActPhysics::Kinematics(beam, target, light, heavy, -1, randEx).GetT1Thresh()};
            if(std::isnan(TbeamCorr) || TbeamCorr < beamThreshold)
                continue;
            kin->SetBeamEnergyAndEx(TbeamCorr, randEx);
            while(theta3CMBefore < 0)
                theta3CMBefore = xs->SampleHist();
            phi3CM = gRandom->Uniform(0, 2 * TMath::Pi());
            phi3CMdeg = (phi3CM - M_PI) * 180.0 / M_PI;
            kin->ComputeRecoilKinematics(theta3CMBefore * TMath::DegToRad(), phi3CM);
            T3Lab = kin->GetT3Lab();
            phi3Lab = kin->GetPhi3Lab();
            theta3Lab = kin->GetTheta3Lab();
            theta3LabSampled = theta3Lab;
            if(!gOpts.thetaFit) // [VAR thetaFit]: no gaussian, MS along the track instead
                ApplyThetaRes(theta3Lab, thetaResFWHM);
            theta3CM = kin->ReconstructTheta3CMFromLab(T3Lab, theta3Lab);
            theta4Lab = kin->GetTheta4Lab();
            phi4Lab = kin->GetPhi4Lab();
            T4Lab = kin->GetT4Lab();
            phi3CM = phi3CM - M_PI;
        }
        else
        {
            kinGen->SetBeamAndExEnergies(TbeamCorr, randEx);
            weight = kinGen->Generate();
            if(neutronPS == 0 && protonPS == 0)
                weight = 1;
            kin = kinGen->GetBinaryKinematics();
            auto LorenztVector3 = kinGen->GetLorentzVector(0);
            auto LorenztVector4 = kinGen->GetLorentzVector(1);
            theta3Lab = LorenztVector3->Theta();
            phi3Lab = LorenztVector3->Phi();
            T3Lab = LorenztVector3->E() - LorenztVector3->M();
            theta3LabSampled = theta3Lab;
            if(!gOpts.thetaFit)
                ApplyThetaRes(theta3Lab, thetaResFWHM);
            theta3CMBefore = kin->ReconstructTheta3CMFromLab(T3Lab, theta3LabSampled) * TMath::RadToDeg();
            theta3CM = kin->ReconstructTheta3CMFromLab(T3Lab, theta3Lab);
            phi3CM = phi3Lab;
            phi3CMdeg = phi3CM * TMath::RadToDeg();
            theta4Lab = LorenztVector4->Theta();
            phi4Lab = LorenztVector4->Phi();
            T4Lab = LorenztVector4->E() - LorenztVector4->M();
        }
        hKin->Fill(theta3LabSampled * TMath::RadToDeg(), T3Lab);
        hThetaCMAll->Fill(theta3CMBefore);
        hThetaLabAll->Fill(theta3Lab * TMath::RadToDeg());
        hPhiAll->Fill(phi3Lab * TMath::RadToDeg());
        hFlow->Fill(0);

        ROOT::Math::XYZVector dirBeamFrame {TMath::Cos(theta3Lab), TMath::Sin(theta3Lab) * TMath::Sin(phi3Lab),
                                            TMath::Sin(theta3Lab) * TMath::Cos(phi3Lab)};
        ROOT::Math::XYZVector heavyBeamFrame {TMath::Cos(theta4Lab), TMath::Sin(theta4Lab) * TMath::Sin(phi4Lab),
                                              TMath::Sin(theta4Lab) * TMath::Cos(phi4Lab)};
        auto beamDir {(vertex - start).Unit()};
        auto dirWorldFrame {runner.RotateToWorldFrame(dirBeamFrame, beamDir)};
        auto heavyWorldFrame {runner.RotateToWorldFrame(heavyBeamFrame, beamDir)};

        double rangeInGas {srim->EvalRange("light", T3Lab)};
        if(gOpts.rangeStrag) // [VAR rangeStrag]
        {
            double sR {srim->EvalLongStraggling("light", rangeInGas)};
            rangeInGas = std::max(0.5, gRandom->Gaus(rangeInGas, sR));
        }
        ROOT::Math::XYZPoint finalPointGas {vertex + rangeInGas * dirWorldFrame.Unit()};
        bool isL1 {0 <= finalPointGas.X() && finalPointGas.X() <= tpc.X() && 0 <= finalPointGas.Y() &&
                   finalPointGas.Y() <= tpc.Y() && 0 <= finalPointGas.Z() && finalPointGas.Z() <= tpc.Z()};
        if(!isL1)
            continue;
        hFlow->Fill(1);
        // [VAR phiFix] phi of the generated track in the convention of MergerData::fPhiLight (atan2(y, z) in
        // the beam frame, deg in (-180, 180])
        double phiCut {phi3CMdeg};
        if(gOpts.phiFix)
            phiCut = std::atan2(dirBeamFrame.Y(), dirBeamFrame.Z()) * TMath::RadToDeg();
        if(phiCut > 0)
            if(phiCut < phiRangePositive.first || phiCut > phiRangePositive.second)
                continue;
        if(phiCut < 0)
            if(phiCut < phiRangeNegative.first || phiCut > phiRangeNegative.second)
                continue;
        hFlow->Fill(2);

        std::map<voxelKey, ActRoot::Voxel> voxelMapLight;
        std::map<voxelKey, ActRoot::Voxel> voxelMapHeavy;
        std::map<voxelKey, ActRoot::Voxel> voxelMapBeam;
        std::vector<XYZPoint> electronsLight;
        std::vector<XYZPoint> electronsHeavy;
        FineMap fineLight, fineHeavy, fineBeam;
        const bool fine {gOpts.NeedFine()};

        DivideTrackInSegments(srim, rangeInGas, dirWorldFrame, vertex, 2.0, 5, voxelMapLight, electronsLight, tpc,
                              "light", fine ? &fineLight : nullptr, gOpts.thetaFit ? lightMass : -1);
        if(gOpts.heavyE) // [VAR heavyE]
            DepositTrackE(srim, "heavy", T4Lab, 1000, heavyWorldFrame, vertex, 2.0, 5, voxelMapHeavy, tpc,
                          fine ? &fineHeavy : nullptr);
        else
            DivideTrackInSegments(srim, 3000, heavyWorldFrame, vertex, 2.0, 5, voxelMapHeavy, electronsHeavy, tpc,
                                  "heavy", fine ? &fineHeavy : nullptr);
        if(gOpts.NeedBeamTrack()) // beam from the entrance to the vertex
            DepositTrackE(srim, "beam", TbeamRand, distToVertex, beamDir, start, 2.0, 5, voxelMapBeam, tpc,
                          fine ? &fineBeam : nullptr);

        std::vector<const FineMap*> fms {&fineLight, &fineHeavy};
        if(gOpts.beamCharge)
            fms.push_back(&fineBeam);
        auto [nPadsLight, nPadsHeavy] = PadsOutExclusionZone(voxelMapLight, voxelMapHeavy, thresholdPadCharge,
                                                             gOpts.beamCharge ? &voxelMapBeam : nullptr, fms);
        int nPadsOutExclusionZone = nPadsLight + nPadsHeavy;
        hPads->Fill(nPadsOutExclusionZone);
        if(nPadsOutExclusionZone < em.nPadsThreshold)
            continue;
        hFlow->Fill(3);

        // ---- Light cluster ----
        std::vector<ActRoot::Voxel> voxelsRaw;
        if(gOpts.getReadout) // [VAR getReadout]
            voxelsRaw = ReadoutLight(fineLight);
        else
        {
            voxelsRaw.reserve(voxelMapLight.size());
            for(const auto& [key, voxel] : voxelMapLight)
                if(!gOpts.voxThr || voxel.GetCharge() * kCalib >= kThrVoxel) // [VAR voxThr]
                    voxelsRaw.push_back(voxel);
        }
        if(voxelsRaw.size() < 3)
        {
            nBadTL++;
            continue;
        }
        ActRoot::Cluster clusterRaw = ActRoot::Cluster();
        clusterRaw.SetVoxels(voxelsRaw);
        clusterRaw.ReFit();
        XYZPoint vertexPad {vertex.X() / voxelSizeXY, vertex.Y() / voxelSizeXY, vertex.Z() / voxelSizeZ};
        auto dirRaw = clusterRaw.GetLine().GetPoint() - vertexPad;
        clusterRaw.SortAlongDir(dirRaw);

        // [VAR rpReco] reconstructed RP
        XYZPoint rpUsed {vertex};
        if(gOpts.rpReco)
            rpUsed = ReconstructRP(clusterRaw, start, beamDir, vertex);
        XYZPoint rpUsedPad {rpUsed.X() / voxelSizeXY, rpUsed.Y() / voxelSizeXY, rpUsed.Z() / voxelSizeZ};

        // Cut in rp.x for the dp channel
        if(light == "1H" && rpUsed.X() > rpXcut)
            continue;
        hFlow->Fill(4);

        const auto lastPoint = VoxelToMM(clusterRaw.GetVoxels().back().GetPosition());
        if(!IsLastVoxelFarFromBorders(lastPoint, tpc))
            continue;
        hFlow->Fill(5);
        if(lastPoint.Z() < em.zMargins.pad || lastPoint.Z() > tpc.Z() - em.zMargins.cathode)
        {
            nZCut++;
            continue;
        }
        hFlow->Fill(6);

        const PointF vertexPadFloat(float(rpUsedPad.X()), float(rpUsedPad.Y()), float(rpUsedPad.Z()));
        double rawTL = ComputeRawTL(clusterRaw, vertexPadFloat);
        if(!std::isfinite(rawTL))
        {
            nBadTL++;
            continue;
        }
        const PointF vertexPointFloat(rpUsed.X(), rpUsed.Y(), rpUsed.Z());
        double TL = ComputeTL(clusterRaw, vertexPointFloat);
        if(!std::isfinite(TL) || TL <= 0)
        {
            nBadTL++;
            continue;
        }
        hFlow->Fill(7);

        // ---- PID cut ----
        bool cutRawTL = (rawTL >= rawTLCut.first && rawTL <= rawTLCut.second);
        hRawTL->Fill(rawTL);
        double Qtot {-1}, rawTLvis {-1}, TLvis {-1}, eps {-1};
        if(gOpts.Pid())
        {
            // pads owned by the beam / heavy: (beam + heavy) integrated charge per pad
            std::map<std::pair<int, int>, double> other;
            for(const auto* fm : {&fineHeavy, &fineBeam})
                for(const auto& [key, q] : *fm)
                    other[{std::get<0>(key), std::get<1>(key)}] += q;
            auto visAll = ReadoutLight(fineLight, &other, std::max(0., gRandom->Gaus(1, kTrackAmpSpread)),
                                       kPadAmpSpread);
            // BreakChi2 of ActRoot (configs/multiaction.conf): voxels with |y - yG| < BeamWindowY = 2.5 pads and
            // |z - zG| < BeamWindowZ = 5 bins of the beam gravity point (first LengthXToBreak = 5 pads) go to the
            // beam cluster. Positions are (index + 0.5), as in MultiStep::ManualIsInBeam
            XYZPoint gBeam {start + beamDir * (2.5 * voxelSizeXY / beamDir.X())};
            const double yG {gBeam.Y() / voxelSizeXY}, zG {gBeam.Z() / voxelSizeZ};
            std::vector<ActRoot::Voxel> vis;
            for(const auto& v : visAll)
            {
                const auto& pv = v.GetPosition();
                bool inBeam {std::abs(pv.Y() + 0.5 - yG) < 2.5 && std::abs(pv.Z() + 0.5 - zG) < 5};
                if(!inBeam)
                    vis.push_back(v);
            }
            bool ok {vis.size() >= 3};
            if(ok)
            {
                ActRoot::Cluster cv;
                cv.SetVoxels(vis);
                cv.ReFit();
                auto dirVis = cv.GetLine().GetPoint() - vertexPad;
                cv.SortAlongDir(dirVis);
                const auto& vv = cv.GetVoxels();
                auto first = vv.front().GetPosition();
                auto last = vv.back().GetPosition();
                auto lineRaw = cv.GetLine();
                rawTLvis = (lineRaw.ProjectionPointOnLine(VoxelCentrePad(first)) -
                            lineRaw.ProjectionPointOnLine(VoxelCentrePad(last)))
                               .R();
                auto lineMM = cv.GetLine();
                lineMM.Scale(voxelSizeXY, voxelSizeZ);
                TLvis = (lineMM.ProjectionPointOnLine(VoxelToMM(first)) - lineMM.ProjectionPointOnLine(VoxelToMM(last)))
                            .R();
                double sFirst = (lineMM.ProjectionPointOnLine(PointF(vertex.X(), vertex.Y(), vertex.Z())) -
                                 lineMM.ProjectionPointOnLine(VoxelToMM(first)))
                                    .R();
                XYZVector u {FittedDirMM(cv, vertex)};
                eps = std::asin(std::min(1., std::abs(u.Z()))) * TMath::RadToDeg();
                Qtot = 0;
                for(const auto& v : vv)
                    Qtot += v.GetCharge();
                hPIDraw->Fill(rawTLvis, Qtot);
                hPIDvis->Fill(TLvis, Qtot);
                hSFirst->Fill(eps, sFirst);
            }
            if(gOpts.pidRawTL1D)
                cutRawTL = ok && rawTLvis >= rawTLCut.first && rawTLvis <= rawTLCut.second;
            else if(gOpts.pidRawTL2D)
                cutRawTL = ok && cuts.IsInside(lightCutName, rawTLvis, Qtot);
            else if(gOpts.eps60) // [VAR eps60] original RawTL cut (from rp) + |eps| < 60 deg of the visible cluster
                cutRawTL = cutRawTL && ok && eps < 60.;
            else if(gOpts.pidTLvis)
            {
                cutRawTL = false;
                if(ok)
                    for(int i = 0; i < 4; i++)
                        if(eps >= epsEdges[i] && eps < epsEdges[i + 1])
                            cutRawTL = tlvisCuts[i]->IsInside(TLvis, Qtot);
            }
        }

        // ---- Angle used in the reconstruction ----
        double thetaRec {theta3Lab};
        if(gOpts.thetaFit)
            thetaRec = ComputeThetaFitted(clusterRaw, rpUsed, beamDir);

        bool isOk {true};
        if(isOk && cutRawTL)
        {
            hFlow->Fill(8);
            double T3Rec {srim->EvalEnergy("light", TL)};
            double ExRec {};
            if(gOpts.beamEmean) // [VAR beamEmean]
            {
                kinRec->SetBeamEnergy(srim->Slow("beam", EbeamEntranceMean, rpUsed.X()));
                ExRec = kinRec->ReconstructExcitationEnergy(T3Rec, thetaRec);
            }
            else
                ExRec = kin->ReconstructExcitationEnergy(T3Rec, thetaRec);
            hKinRec->Fill(thetaRec * TMath::RadToDeg(), T3Rec);
            hEx->Fill(ExRec, weight);
            hRP_X->Fill(rpUsed.X());
            hRP->Fill(rpUsed.X(), rpUsed.Y());
            hTheta3CM->Fill(theta3CMBefore);
            hTheta3Lab->Fill(theta3Lab * TMath::RadToDeg());
            Eex_tree = ExRec;
            theta3CM_tree = theta3CM * TMath::RadToDeg();
            theta3CMBefore_tree = theta3CMBefore;
            EVertex_tree = T3Rec;
            TL_tree = TL;
            RawTL_tree = rawTL;
            LastPosX_tree = lastPoint.X();
            LastPosY_tree = lastPoint.Y();
            LastPosZ_tree = lastPoint.Z();
            vertexX_tree = vertex.X();
            vertexY_tree = vertex.Y();
            rpXrec_tree = rpUsed.X();
            nPadsOut_tree = nPadsOutExclusionZone;
            nPadsOutLight_tree = nPadsLight;
            nPadsOutHeavy_tree = nPadsHeavy;
            theta3Lab_tree = thetaRec * TMath::RadToDeg();
            theta3LabTrue_tree = theta3LabSampled * TMath::RadToDeg();
            phi3CM_tree = phi3CM;
            phiLab_tree = std::atan2(dirBeamFrame.Y(), dirBeamFrame.Z()) * TMath::RadToDeg();
            theta4Lab_tree = theta4Lab;
            phi4Lab_tree = phi4Lab;
            weight_tree = weight;
            Qtot_tree = Qtot;
            RawTLvis_tree = rawTLvis;
            TLvis_tree = TLvis;
            eps_tree = eps;
            outTree->Fill();
        }
    }

    std::cout << RESET << "\nEvents rejected for invalid TL: " << nBadTL << '\n';
    std::cout << "Events rejected by z fiducial cut: " << nZCut << '\n';

    auto* effCM {new TEfficiency {*hTheta3CM, *hThetaCMAll}};
    effCM->SetNameTitle("effCM", " #epsilon_{TOT} (#theta_{CM});#epsilon;#theta_{CM} [#circ]");
    auto* effLab {new TEfficiency {*hTheta3Lab, *hThetaLabAll}};
    effLab->SetNameTitle("effLab", "#epsilon_{TOT} (#theta_{Lab});#epsilon;#theta_{Lab} [#circ]");

    if(!inspect)
    {
        outFile->cd();
        outTree->Write();
        effCM->Write();
        effLab->Write();
        hRP->Write("hRP");
        hRawTL->Write("hRawTL");
        hPads->Write("hPads");
        hFlow->Write("hFlow");
        hThetaCMAll->Write("hThetaCMAll");
        hTheta3CM->Write("hTheta3CM");
        hEx->Write("hEx");
        if(gOpts.Pid())
        {
            hPIDraw->Write();
            hPIDvis->Write();
            hSFirst->Write();
        }
        TParameter<double>("kCalib", kCalib).Write();
        TNamed("variant", variant.c_str()).Write();
        outFile->Close();
        delete outFile;
        outFile = nullptr;
    }
    delete srim;
    if(isThereXS)
        delete xs;
}
#endif
