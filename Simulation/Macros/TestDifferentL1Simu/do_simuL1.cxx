#ifndef triumf_all_cxx
#define triumf_all_cxx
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
#include "TEfficiency.h"
#include "TF1.h"
#include "TFile.h"
#include "TGenPhaseSpace.h"
#include "TGraphErrors.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TMath.h"
#include "TPolyLine3D.h"
#include "TROOT.h"
#include "TRandom.h"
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

std::pair<double, double> SampleCM()
{
    auto theta {TMath::ACos(gRandom->Uniform(-1, 1))};
    auto phi {gRandom->Uniform(0, TMath::TwoPi())};
    return {theta, phi};
}

void ApplyNaN(double& e, double t = 0, const std::string& comment = "stopped")
{
    if(e <= t)
        e = std::nan(comment.c_str());
}

// Angular resolution (FWHM, deg) depending on the light particle:
// 1H -> 6 deg, anything else (2H, 3H) -> 3.5 deg
double GetThetaResFWHM(const std::string& light)
{
    if(light == "1H")
        return thetaResFWHMProton;
    return thetaResFWHMDefault;
}

// Cut in rp.x (mm) for the dp channel (light = 1H): 230 for the 7Li beam, 240 otherwise
double GetRpXcut(const std::string& beam, double ex)
{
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
// Polya function for gain distribution in Micromegas
// ============================================================
// double Polya(double Gmean, double theta)
// {
//     static std::mt19937 gen(std::random_device {}());
//     std::gamma_distribution<double> gamma(theta + 1.0, Gmean / (theta + 1.0));
//     return gamma(gen);
// }

double PolyaGamma(double k, double beta)
{
    static thread_local std::mt19937 gen(0); // cada hilo tiene su RNG
    static thread_local std::gamma_distribution<double> gamma;

    // Reconstruye solo si los parámetros cambian
    static thread_local double last_k = -1.0;
    static thread_local double last_beta = -1.0;

    if(k != last_k || beta != last_beta)
    {
        gamma = std::gamma_distribution<double>(k, beta);
        last_k = k;
        last_beta = beta;
    }

    return gamma(gen);
}

double PolyaFast(double Gmean, double theta)
{
    static thread_local std::mt19937 gen(0);
    static thread_local std::uniform_real_distribution<double> U(0.0, 1.0);
    double u = U(gen);
    return Gmean * pow(u, -1.0 / (theta + 1)); // aproximación rápida de Polya
}

// Get XS files depending on the reaction in place
bool GetXS(const std::string& target, const std::string& light, const std::string& beam, double Ex,
           ActSim::CrossSection* xs)
{
    bool isThereXS {};
    if(target == "2H" && light == "1H" && beam == "11Li")
    {
        isThereXS = true;
        if(Ex == 0.)
        {
            TString data_to_read {TString::Format("../../Inputs/xs/%s/dp/angs12nospin.dat", beam.c_str())};
            xs->ReadFile(data_to_read.Data());
            std::cout << "Total xs: " << xs->GetTotalXSmbarn() << std::endl;
        }
        else if(Ex == 0.130)
        {
            TString data_to_read {TString::Format("../../Inputs/xs/%s/dp/angp12nospin.dat", beam.c_str())};
            xs->ReadFile(data_to_read.Data());
            std::cout << "Total xs: " << xs->GetTotalXSmbarn() << std::endl;
        }
        else if(Ex == 0.435)
        {
            TString data_to_read {TString::Format("../../Inputs/xs/%s/dp/angp32nospin.dat", beam.c_str())};
            xs->ReadFile(data_to_read.Data());
            std::cout << "Total xs: " << xs->GetTotalXSmbarn() << std::endl;
        }
        else if(Ex == 2.)
        {
            TString data_to_read {TString::Format("../../Inputs/xs/%s/dp/angd52nospin.dat", beam.c_str())};
            xs->ReadFile(data_to_read.Data());
            std::cout << "Total xs: " << xs->GetTotalXSmbarn() << std::endl;
        }
        else if(Ex == 5.)
        {
            TString data_to_read {TString::Format("../../Inputs/xs/%s/dp/angd52nospin.dat", beam.c_str())};
            xs->ReadFile(data_to_read.Data());
            std::cout << "Total xs: " << xs->GetTotalXSmbarn() << std::endl;
        }
    }
    else if(target == "2H" && light == "2H" && beam == "11Li")
    {
        if(Ex == 0.)
        {
            isThereXS = true;
            TString data_to_read {TString::Format("../../Inputs/xs/%s/dd/elastic.dat", beam.c_str())};
            xs->ReadFile(data_to_read.Data());
            std::cout << "Total xs: " << xs->GetTotalXSmbarn() << std::endl;
        }
    }
    else if(target == "2H" && light == "2H" && beam == "7Li")
    {
        if(Ex == 0.)
        {
            isThereXS = true;
            TString data_to_read {TString::Format("../../Inputs/xs/%s/dd/elastic_DA1pcorr.dat", beam.c_str())};
            xs->ReadFile(data_to_read.Data());
            std::cout << "Total xs: " << xs->GetTotalXSmbarn() << std::endl;
        }
        else if(Ex == 0.477)
        {
            isThereXS = true;
            TString data_to_read {TString::Format("../../Inputs/xs/%s/dd/g1.dat", beam.c_str())};
            xs->ReadFile(data_to_read.Data());
            std::cout << "Total xs: " << xs->GetTotalXSmbarn() << std::endl;
        }
    }
    else if(target == "2H" && light == "1H" && beam == "7Li")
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

// ============================================================
// Divide segment → electrons → voxels
// ============================================================
void DivideSegmentInPortions(double eLoss, int nPortions, const XYZPoint& center,
                             std::map<voxelKey, ActRoot::Voxel>& voxelMap, std::vector<XYZPoint>& electrons,
                             ActRoot::TPCParameters& tpc)
{
    if(eLoss <= 0 || nPortions <= 0)
        return;

    const double W = 36.4 * 0.95 + 34.3 * 0.05; // eV / electron in 95% D2 + 5% CF4
    const double diffT = 0.06;                  // mm / sqrt(mm) - Approx from data
    const double diffL = 0;                     // mm / sqrt(mm) No diffusion in z direction

    // Height in Z coordinate - distance to pad plane. Pad plane is at Z = 0 and rp is assumed to be at Z = 110.
    // Thus the z coordinate is the distance to the pad plane.
    double h = center.Z();
    if(h <= 0)
        return;

    double sigmaT = diffT * std::sqrt(h);
    double sigmaL = diffL * std::sqrt(h);

    // =====================================================
    // EARLY GEOMETRIC REJECTION (CRITICAL SPEEDUP)
    // =====================================================

    const double difXmax = tpc.X() + 20;
    const double difYmax = tpc.Y() + 20;

    if(center.X() < -20 || center.X() > difXmax || center.Y() < -20 || center.Y() > difYmax)
    {
        return; // entire cloud cannot reach pad plane
    }
    // =====================================================

    double portionE = eLoss / nPortions; // MeV
    double meanNe = portionE * 1e6 / W;

    for(int i = 0; i < nPortions; i++)
    {
        int nElectrons = gRandom->Poisson(meanNe);
        if(nElectrons <= 0)
            continue;

        // Generamos posiciones de electrones con difusión
        std::map<voxelKey, int> electronsPerVoxel;

        for(int e = 0; e < nElectrons; e++)
        {
            double x = gRandom->Gaus(center.X(), sigmaT);
            double y = gRandom->Gaus(center.Y(), sigmaT);
            double z = gRandom->Gaus(center.Z(), sigmaL);

            // XY binned in pads, Z binned in time bins (converted to mm by the drift velocity)
            int ix = int(std::floor(x / voxelSizeXY));
            int iy = int(std::floor(y / voxelSizeXY));
            int iz = int(std::floor(z / voxelSizeZ));

            if(ix < 0 || ix >= int(tpc.X() / voxelSizeXY) || iy < 0 || iy >= int(tpc.Y() / voxelSizeXY) || iz < 0)
                continue;

            voxelKey key {ix, iy, iz};
            electronsPerVoxel[key]++;
        }

        // Generamos la Polya **una vez por voxel**
        // (Gamma additivity: the total charge per pad summed over iz is statistically
        //  independent of the Z binning)
        for(auto& [key, nElec] : electronsPerVoxel)
        {
            double k = nElec * (theta + 1.0);
            double beta = Gmean / (theta + 1.0);
            double totalGain = PolyaGamma(k, beta);

            AddChargeToVoxel(key, totalGain, voxelMap);
        }
    }
}

// ============================================================
// Divide track using SRIM
// ============================================================
void DivideTrackInSegments(ActPhysics::SRIM* srim, double range, const XYZVector& dirIn, const XYZPoint& rp,
                           double step, int nSub, std::map<voxelKey, ActRoot::Voxel>& voxelMap,
                           std::vector<XYZPoint>& electrons, ActRoot::TPCParameters& tpc,
                           std::string particleType = "heavy")
{
    XYZVector dir = dirIn.Unit();
    double E = srim->EvalInverse(particleType, range);

    for(double r = 0; r < range; r += step)
    {
        double Epost = srim->Slow(particleType, E, step);
        double eLoss = E - Epost;
        E = Epost;

        if(eLoss <= 0)
            continue;

        XYZPoint center = rp + dir * (r + 0.5 * step);
        //  deltaZ > 0  -> track goes to larger Z (away from pad plane) - 146 mm to cathode
        //  deltaZ < 0  -> track goes to smaller Z (closer to pad plane) - 110 mm to pad plane
        // double DeltaZ = center.Z() - rp.Z();
        if(center.Z() <= 0 || center.Z() > 256)
            continue;

        DivideSegmentInPortions(eLoss, nSub, center, voxelMap, electrons, tpc);
    }
}

// ============================================================
// Count pads outside exclusion zone (not taking into account angle or charge deposition)
// ============================================================
std::pair<int, int> PadsOutExclusionZone(const std::map<voxelKey, ActRoot::Voxel>& voxelMapLight,
                                         const std::map<voxelKey, ActRoot::Voxel>& voxelMapHeavy,
                                         float thresholdCharge = 0)
{
    // For each pad (ix, iy): {charge from light, charge from heavy}, summed over all iz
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

    int nLight = 0;
    int nHeavy = 0;
    for(const auto& [pad, q] : padCharge)
    {
        if(q.first + q.second > thresholdCharge)
        {
            if(q.first >= q.second)
                nLight++;
            else
                nHeavy++;
        }
    }
    return {nLight, nHeavy};
}

bool IsLastVoxelFarFromBorders(const ActRoot::Voxel::XYZPointF& lastPoint, const ActRoot::TPCParameters& tpc)
{
    return (lastPoint.X() > validationZone && lastPoint.X() < tpc.X() - validationZone &&
            lastPoint.Y() > validationZone && lastPoint.Y() < tpc.Y() - validationZone);
}

// ============================================================
// Fiducial cut in z of the last voxel, equivalent to the per-run zDrift cut of Pipe0_PreProcess.
// In the data the cut is at (meanEdge +- nSigma * sigmaEdge). The edge position moves with the beam z (and
// with the drift velocity mismatch), but what removes real events is the margin nSigma * sigma to the edge.
// The simulation works in absolute z (pads at z = 0, cathode at z = tpc.Z()), so only the margins are used:
// cut at z < nSigma * sigmaStart and z > tpc.Z() - nSigma * sigmaEnd.
// ============================================================
struct ZMargins
{
    double pad {};     // mm from the pad plane (z = 0)
    double cathode {}; // mm from the cathode (z = tpc.Z())
};

// Mean margins (nSigma * sigma) of the runs in [runMin, runMax] of the per-run file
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
        throw std::runtime_error("No runs in [" + std::to_string(runMin) + ", " + std::to_string(runMax) + "] in " +
                                 file);
    ZMargins m {nSigma * sumS / n, nSigma * sumE / n};
    std::cout << "Z margins runs " << runMin << "-" << runMax << " (" << n << " runs): pad = " << m.pad
              << " mm, cathode = " << m.cathode << " mm\n";
    return m;
}

// Run range of the z chunk associated to each emittance period
std::pair<int, int> GetZRunRange(const std::string& beam, const std::string& periodLabel)
{
    if(beam == "7Li")
        return {66, 82};
    if(periodLabel == "pre")
        return {19, 65}; // 11Li before the 7Li beam
    return {95, 122};    // 11Li after the 7Li beam
}

// ============================================================
// Track length helpers, replicating ActRoot::MergerDetector::TrackLengthFromLightIt
// - The line is fitted ONCE, in pad units (voxel indices; the fitter adds +0.5 to each coordinate itself).
// - RawTL (scale = false): RP (vertex in pad units, no offset) and last voxel (+0.5 offset, centred)
//         projected on the pad-unit line.
// - TL    (scale = true, UseRP): line scaled to mm (Line::Scale), begin = RP (vertex), end = last voxel
//         scaled with ScalePoint(..., true) i.e. (index + 0.5) * scale.
// The cluster must be sorted along the track beforehand.
// ============================================================
using PointF = ActRoot::Voxel::XYZPointF;

// index -> voxel centre in pad units (ScalePoint(p, 1, 1, true): point += (0.5, 0.5, 0.5))
PointF VoxelCentrePad(const PointF& p)
{
    return PointF(p.X() + 0.5f, p.Y() + 0.5f, p.Z() + 0.5f);
}

// index -> voxel centre in mm (ScalePoint(p, padSide, driftFactor, true): (point + 0.5) * scale)
PointF VoxelToMM(const PointF& p)
{
    return PointF(float((p.X() + 0.5) * voxelSizeXY), float((p.Y() + 0.5) * voxelSizeXY),
                  float((p.Z() + 0.5) * voxelSizeZ));
}

// rpPad: vertex in pad units (continuous, NOT offset: it is a real position, not a bin)
double ComputeRawTL(ActRoot::Cluster& cluster, const PointF& rpPad)
{
    const auto& vox = cluster.GetVoxels();
    if(vox.empty())
        return -1.;
    auto line = cluster.GetLine();                       // copy, pad units
    auto end = VoxelCentrePad(vox.back().GetPosition()); // last voxel centred before projecting
    return (line.ProjectionPointOnLine(rpPad) - line.ProjectionPointOnLine(end)).R();
}

double ComputeTL(ActRoot::Cluster& cluster, const PointF& rp)
{
    const auto& vox = cluster.GetVoxels();
    if(vox.empty())
        return -1.;
    auto line = cluster.GetLine(); // copy to avoid modifying the cluster
    line.Scale(voxelSizeXY, voxelSizeZ);
    auto end = VoxelToMM(vox.back().GetPosition());
    return (line.ProjectionPointOnLine(rp) - line.ProjectionPointOnLine(end)).R();
}

double ComputeThetaFitted(ActRoot::Cluster& cluster, const XYZPoint& vertex, const XYZVector& beamDir)
{
    const auto& vox = cluster.GetVoxels();
    if(vox.empty())
        return std::nan("");
    auto line = cluster.GetLine();
    line.Scale(voxelSizeXY, voxelSizeZ);
    XYZVector dir {line.GetDirection()};
    auto end = VoxelToMM(vox.back().GetPosition());
    XYZVector toEnd {end.X() - vertex.X(), end.Y() - vertex.Y(), end.Z() - vertex.Z()};
    if(dir.Dot(toEnd) < 0)
        dir = -dir;
    return std::acos(beamDir.Unit().Dot(dir.Unit())); // rad; ×RadToDeg if you want deg like GetTheta3D
}

void do_simuL1(const std::string& beam, const std::string& target, const std::string& light, const std::string& heavy,
               int neutronPS, int protonPS, double Tbeam, double Ex, bool inspect, const std::string& outFileName)
{
    // set batch mode if inspect is false
    if(!inspect)
        gROOT->SetBatch(true);
    // Set whether is PS or not
    bool isPS {(neutronPS > 0) || (protonPS > 0)};
    // Set number of iterations
    const int niter {static_cast<int>(inspect ? 1e5 : (isPS ? 8e5 : 2e6))};
    gRandom->SetSeed(0);
    // Angular resolution (FWHM, deg) depending on the light particle (1H -> 6, otherwise 3.5)
    const double thetaResFWHM {GetThetaResFWHM(light)};
    std::cout << "Angular resolution FWHM for light = " << light << ": " << thetaResFWHM << " deg" << '\n';
    // Cut in rp.x for the dp channel depending on the beam (230 for 7Li, 240 otherwise)
    const double rpXcut {GetRpXcut(beam, Ex)};
    // if(light == "1H" && Ex == 0.0)
    //     std::cout << "RP x cut for beam = " << beam << ": " << rpXcut << " mm" << '\n';
    // Runner: contains utility functions to execute multiple actions as rotate directions
    ActSim::Runner runner(nullptr, nullptr, gRandom, 0);
    // Initialize detectors
    // TPC
    ActRoot::TPCParameters tpc {"Actar"};
    std::cout << "TPC: " << tpc.X() << " " << tpc.Y() << " " << tpc.Z() << '\n';
    // Vertex sampling and beam z variables
    // Each emittance entry: {histogram, fraction of beam time}
    struct EmittanceEntry
    {
        TH3D* hist {};
        double fraction {};
        int nPadsThreshold {nPadsThresholdDefault};
        ZMargins zMargins {}; // z fiducial margins of the run chunk associated to this period
    };
    std::vector<EmittanceEntry> emittances;

    if(beam == "7Li")
    {
        auto f = std::make_unique<TFile>(("../../../Macros/Emittance/Outputs/histos" + beam + ".root").c_str());
        auto* h = f->Get<TH3D>("h3d");
        if(!h)
            throw std::runtime_error("Could not load beam emittance histogram for 7Li");
        h->SetDirectory(nullptr);
        const auto [rmin, rmax] = GetZRunRange(beam, "");
        emittances.push_back({h, 1.0, nPadsThresholdDefault, GetZMargins(rmin, rmax)});
    }
    else if(beam == "11Li")
    {
        // Split of the "pre" label before / after the L1 threshold change (run 58)
        const std::string preLabel {"pre"}; // must match the suffix in the periods file
        double fracPreBefore {0.}, fracPreAfter {1.};
        {
            std::string splitPath {"../../Inputs/Efficiencies/triggerL1Periods_" + beam + ".dat"};
            std::ifstream fs(splitPath);
            if(!fs.is_open())
                throw std::runtime_error("Could not open pre split file: " + splitPath);
            std::string key;
            double val;
            double before {-1}, after {-1};
            while(fs >> key >> val)
            {
                if(key == "before")
                    before = val;
                else if(key == "after")
                    after = val;
            }
            if(before < 0 || after < 0 || before + after <= 0)
                throw std::runtime_error("Invalid pre split file: " + splitPath);
            fracPreBefore = before / (before + after); // normalised, works with % or fractions
            fracPreAfter = after / (before + after);
        }

        std::string datPath {"../../Inputs/Efficiencies/beamEmittancePeriods_And_Zoffsets_" + beam + ".dat"};
        std::ifstream finEm(datPath);
        if(!finEm.is_open())
            throw std::runtime_error("Could not open emittance periods file: " + datPath);
        std::string suffix;
        double frac;
        double offset; // read but not used in L1
        while(finEm >> suffix >> frac >> offset)
        {
            std::string fname = "../../../Macros/Emittance/Outputs/histos" + beam + "_" + suffix + ".root";
            auto f = std::make_unique<TFile>(fname.c_str());
            auto* h = f->Get<TH3D>("h3d");
            if(!h)
                throw std::runtime_error("Could not load beam emittance histogram: " + fname);
            h->SetDirectory(nullptr);

            // z fiducial margins of the run chunk associated to this period
            const auto [rmin, rmax] = GetZRunRange(beam, suffix);
            const auto zm = GetZMargins(rmin, rmax);

            if(suffix == preLabel)
            {
                // Same histogram, two entries with different pad threshold
                emittances.push_back({h, frac * fracPreBefore, nPadsThresholdPreBeforeL1, zm});
                emittances.push_back({h, frac * fracPreAfter, nPadsThresholdDefault, zm});
                std::cout << "Loaded emittance: " << fname << " split -> before (" << frac * fracPreBefore << ", "
                          << nPadsThresholdPreBeforeL1 << " pads), after (" << frac * fracPreAfter << ", "
                          << nPadsThresholdDefault << " pads)\n";
            }
            else
            {
                emittances.push_back({h, frac, nPadsThresholdDefault, zm});
                std::cout << "Loaded emittance: " << fname << " (fraction = " << frac << ")\n";
            }
        }
        finEm.close();
    }
    // No silicons for L1

    const double zMeanEntrance {
        110}; // Mean position of ACTAR entrance (exp values z position are not refered to a certain point)
    // IMPORTANT: Pad plane is in z = 0, so the z position is the distance to the pad plane directly.
    const double zVertexSigma {0.81}; // From emitance study / always  around the same)

    // Names for the cut files
    std::string light_name {};
    if(light == "1H")
        light_name = "p";
    else if(light == "2H")
        light_name = "d";
    else if(light == "3H")
        light_name = "t";
    // Experimental cut for L1: only one layer ("l1"), file pid_<light_name>_l1_<beam>.root
    // The X range of the graphical cut is used as the RawTL window (pad units)
    ActRoot::CutsManager<std::string> cuts;
    const std::string cut_type {"l1"};
    const std::string lightCutName {light + cut_type};
    std::pair<double, double> rawTLCut {0., 1e9}; // default: accept everything
    cuts.ReadCut(lightCutName, TString::Format("../../../PostAnalysis/Cuts/pid_%s_%s_%s.root", light_name.c_str(),
                                               cut_type.c_str(), beam.c_str())
                                   .Data());
    if(cuts.GetCut(lightCutName))
    {
        rawTLCut = cuts.GetXRange(lightCutName);
        std::cout << BOLDGREEN << "-> RawTL range for " << lightCutName << ": [" << rawTLCut.first << ", "
                  << rawTLCut.second << "]" << RESET << '\n';
    }
    else
    {
        std::cout << BOLDRED << "do_simuL1(): could not read PID cut for " << light << " in " << cut_type
                  << " -> using default RawTL cut (no cut)" << RESET << '\n';
    }


    // Sigmas
    const double sigmaPercentBeam {0.0019}; // 0,19% beam energy spread (meassured by operators)
    // Flags for resolution
    bool RestOfBeamLine {true}; // If true enables CFA and mylar of entrance
    bool exResolution {true};

    // SRIM
    auto* srim {new ActPhysics::SRIM};
    std::string path {"../../../Calibrations/SRIM/"};
    std::string gas {"900mb_CF4_95-5"};
    std::string CFAgas {"6mb_butane"};
    std::string Mylar {"Mylar"};
    std::string silicon {"silicon"};
    srim->ReadTable("beam", path + beam + "_" + gas + ".txt");
    // srim->ReadTable("beamCFA", path + beam + "_" + CFAgas + ".txt");
    srim->ReadTable("beamMylar", path + beam + "_" + Mylar + ".txt");
    srim->ReadTable("light", path + light + "_" + gas + ".txt");
    srim->ReadTable("heavy", path + heavy + "_" + gas + ".txt");
    srim->ReadTable("lightInSil", path + light + "_" + silicon + ".txt");
    srim->ReadTable("heavyInSil", path + heavy + "_" + silicon + ".txt");
    // srim->SetStragglingLISE("heavyInSil", "../../../Calibrations/LISE files/" + heavy + "_silicon" + ".txt");
    // srim->SetStragglingLISE("heavy", "../../../Calibrations/LISE files/" + heavy + "_gas_95-5" + ".txt");
    // srim->SetStragglingLISE("lightInSil", "../../../Calibrations/LISE files/" + light + "_silicon" + ".txt");
    // srim->SetStragglingLISE("light", "../../../Calibrations/LISE files/" + light + "_gas_95-5" + ".txt");
    // srim->SetStragglingLISE("beamMylar", "../../../Calibrations/LISE files/" + beam + "_Mylar" + ".txt");
    // srim->SetStragglingLISE("beamCFA", "../../../Calibrations/LISE files/" + beam + "_gasCFA" + ".txt");
    // srim->SetStragglingLISE("beam", "../../../Calibrations/LISE files/" + beam + "_gas_95-5" + ".txt");

    // Kinematics
    auto* kinTheo {new ActPhysics::Kinematics {beam, target, light, heavy, Tbeam, Ex}};
    auto* kin {new ActPhysics::Kinematics {beam, target, light, heavy, Tbeam, Ex}};
    auto* kinGen {new ActSim::KinematicGenerator {beam, target, light, heavy, protonPS, neutronPS}};

    // cross section sampler
    auto* xs {new ActSim::CrossSection()};
    bool isThereXS {};
    if(neutronPS == 0 && protonPS == 0)
    {
        isThereXS = GetXS(target, light, beam, Ex, xs);
    }
    // isThereXS = true;
    // xs->ReadFile("../../../Fits/7Li_dp/Inputs/gs_Daehnik_Delaroche_myself/21.g0");
    double alpha {1.};
    double NLi11 {9.87839e8};              // Counts in CFA trigger corrected by CFA/F2 ratio
    double NLi7 {2.08039e8};               // Counts in CFA trigger corrected by CFA/F2 ratio
    double Nd {4.6688e19 * 25.6 * 0.8877}; // atom density, 25,6 cm long, 88.77% d2
    if(isThereXS)
    {
        if(beam == "7Li")
        {
            alpha = (NLi7 * Nd * xs->GetTotalXScm2()) / niter;
        }
        else if(beam == "11Li")
        {
            alpha = (NLi11 * Nd * xs->GetTotalXScm2()) / niter;
        }
        std::cout << "Alpha: " << alpha << std::endl;
    }
    // Declare histograms
    // kinematics and angles
    auto hKin {HistConfig::KinEl.GetHistogram()};
    auto hTheta3CM {HistConfig::ThetaCM.GetHistogram()};
    auto hThetaCMAll {HistConfig::ThetaCM.GetHistogram()};
    hThetaCMAll->SetTitle("Theta3CM all;#theta_{CM} [#circ];Counts");
    auto hThetaLabAll {HistConfig::ThetaCM.GetHistogram()};
    hThetaLabAll->SetTitle("Theta3Lab all;#theta_{Lab} [#circ];Counts");
    auto hTheta3Lab {HistConfig::ThetaCM.GetHistogram()};
    hTheta3Lab->SetTitle("Theta3Lab;#theta_{Lab} [#circ];Counts");
    auto hPhiAll {HistConfig::PhiCM.GetHistogram()};
    hPhiAll->SetTitle("Phi3CM all;#phi_{CM} [#circ];Counts");
    auto hPhi3CM {HistConfig::PhiCM.GetHistogram()};
    hPhi3CM->SetTitle("Phi3CM;#phi_{CM} [#circ];Counts");
    // Reconstructed histos
    auto hEx {HistConfig::Ex.GetHistogram()};
    auto hKinRec {HistConfig::Kin.GetHistogram()};
    hKinRec->SetTitle("Reconstructed Kinetic Energy;#theta_{Lab} [#circ];E_{Vertex} [MeV]");
    auto hRP_X {HistConfig::RPx.GetHistogram()};
    hRP_X->SetTitle("Reconstructed RP;X [mm];Counts");
    auto hRP {HistConfig::RP.GetHistogram()};
    hRP->SetTitle("Reconstructed RP;RP X [mm];RP Y [mm]");
    // L1 specific histos
    auto hPads {new TH1D("hPads", "Number of pads hit out of exclusion zone;Pads;Counts", 50, 0, 50)};
    auto hRawTL {new TH1D("hRawTL", "RawTL (pad units);RawTL [pad units];Counts", 300, 0, 150)};

    // File to save data (path decided by the caller)
    auto outFile {new TFile(outFileName.c_str(), inspect ? "read" : "recreate")};
    auto* outTree {new TTree("SimulationTTree", "A TTree containing only our Eex obtained by simulation")};
    if(inspect)
        outTree->SetDirectory(nullptr);
    double theta3CM_tree {};
    outTree->Branch("theta3CM", &theta3CM_tree);
    double Eex_tree {};
    outTree->Branch("Eex", &Eex_tree);
    double TL_tree {};
    outTree->Branch("TL", &TL_tree);
    double RawTL_tree {};
    outTree->Branch("RawTL", &RawTL_tree);
    double LastPosX_tree {};
    outTree->Branch("LastPosX", &LastPosX_tree);
    double LastPosY_tree {};
    outTree->Branch("LastPosY", &LastPosY_tree);
    double LastPosZ_tree {};
    outTree->Branch("LastPosZ", &LastPosZ_tree);
    double vertexX_tree {};
    outTree->Branch("vertexX", &vertexX_tree);
    double vertexY_tree {};
    outTree->Branch("vertexY", &vertexY_tree);
    double nPadsOut_tree {};
    outTree->Branch("nPads", &nPadsOut_tree);
    double nPadsOutLight_tree {};
    outTree->Branch("nPadsLight", &nPadsOutLight_tree);
    double nPadsOutHeavy_tree {};
    outTree->Branch("nPadsHeavy", &nPadsOutHeavy_tree);
    double EVertex_tree {};
    outTree->Branch("EVertex", &EVertex_tree);
    double theta3Lab_tree {};
    outTree->Branch("theta3Lab", &theta3Lab_tree);
    double phi3CM_tree {};
    outTree->Branch("phi3CM", &phi3CM_tree);
    // double ExFitted_tree {};
    // outTree->Branch("EexFitted", &ExFitted_tree);
    // double theta3LabFitted_tree {};
    // outTree->Branch("theta3LabFitted", &theta3LabFitted_tree);
    double weight_tree {};
    outTree->Branch("weight", &weight_tree);
    double theta4Lab_tree {};
    outTree->Branch("theta4Lab", &theta4Lab_tree);
    double phi4Lab_tree {};
    outTree->Branch("phi4Lab", &phi4Lab_tree);

    // ---- SIMU STARTS HERE ----
    ROOT::EnableImplicitMT();

    // RUN!
    // print fancy info (dont pay attention to this)
    std::cout << BOLDMAGENTA << "Running for Ex = " << Ex << " MeV" << RESET << '\n';
    std::cout << BOLDGREEN;
    const int percentPrint {5};
    int step {niter / (100 / percentPrint)};
    int nextPrint {step};
    int percent {};
    int nBadTL {}; // events rejected because RawTL / TL (or the fit) was NaN / non-positive
    int nZCut {};  // events rejected by the z fiducial cut (margins to pad plane / cathode)
    for(int it = 0; it < niter; it++)
    {
        // Print progress
        if(it >= nextPrint)
        {
            percent = 100 * (it + 1) / niter;
            int nchar {percent / percentPrint};
            std::cout << "\r" << std::string((int)(percent / percentPrint), '|') << percent << "%";
            std::cout.flush();
            nextPrint += step;
        }
        // Sample vertex position
        // Pick emittance histogram according to beam-time fractions
        const EmittanceEntry& em = [&]() -> const EmittanceEntry&
        {
            double rEm = gRandom->Uniform();
            double accEm = 0.0;
            for(const auto& e : emittances)
            {
                accEm += e.fraction;
                if(rEm < accEm)
                    return e;
            }
            return emittances.back();
        }();
        auto [start, vertex] {SampleVertex(zMeanEntrance, zVertexSigma, em.hist, tpc.X())};
        auto distToVertex {(vertex - start).R()};

        // Randomize (if needed) Ex in a BW distribution
        double randEx = Ex;
        if(exResolution && isThereXS && light == "1H" && beam == "11Li")
        {
            if(Ex == 0)
            {
                randEx = gRandom->BreitWigner(Ex, 0.1);
            }
            else if(Ex == 0.130)
            {
                randEx = gRandom->BreitWigner(Ex, 0.015);
            }
            else if(Ex == 0.435)
            {
                randEx = gRandom->BreitWigner(Ex, 0.08);
            }
            else if(Ex == 2)
            {
                randEx = gRandom->BreitWigner(Ex, 0.08);
            }
            else if(Ex == 5)
            {
                randEx = gRandom->BreitWigner(Ex, 0.08);
            }
        }
        // Randomize beam energy, slow beam with straggling and check if reaction can happen
        auto TbeamRand = RandomizeBeamEnergy(Tbeam, sigmaPercentBeam * Tbeam);
        if(RestOfBeamLine)
        {
            // TbeamRand = srim->SlowWithStraggling("beamCFA", TbeamRand, 19);       // Gas CFA
            TbeamRand = srim->SlowWithStraggling("beamMylar", TbeamRand, 0.0168); // All mylar
            TbeamRand = srim->SlowWithStraggling(
                "beam", TbeamRand, 60); // Gas before pad plane (approximation, not taking into account the angle)
        }
        auto TbeamCorr {srim->SlowWithStraggling("beam", TbeamRand, distToVertex)};
        // Initialize variables for both methods, kinGen and kin
        double T3Lab {};
        double T4Lab {};
        double theta3Lab {};
        double theta3LabSampled {};
        double phi3Lab {};
        double theta4Lab {};
        double phi4Lab {};
        double theta3CM {};
        double phi3CM {};
        double phi3CMdeg {}; // Variable to do experimental cuts in phi3CM, in deg
        double theta3CMBefore {-1};
        double weight {1.};
        // Sample kinematics, diferent method depending on existance of xs and particles in ps
        if(isThereXS)
        {
            auto beamThreshold {ActPhysics::Kinematics(beam, target, light, heavy, -1, randEx).GetT1Thresh()};
            if(std::isnan(TbeamCorr) || TbeamCorr < beamThreshold)
            {
                continue;
            }
            kin->SetBeamEnergyAndEx(TbeamCorr, randEx);
            // Sample angle with xs
            while(theta3CMBefore < 0)
            {
                // theta3CMBefore = xs->SampleCDF(gRandom->Uniform());
                theta3CMBefore = xs->SampleHist();
                // std::cout << theta3CMBefore << std::endl;
            } // sample in deg
            phi3CM = gRandom->Uniform(0, 2 * TMath::Pi());
            // Define for the experiment cuts the phi between -180 and 180 (now is 0 and 2pi)
            phi3CMdeg = (phi3CM - M_PI) * 180.0 / M_PI;
            kin->ComputeRecoilKinematics(theta3CMBefore * TMath::DegToRad(), phi3CM);
            // Get Lab kinematics
            T3Lab = kin->GetT3Lab();
            phi3Lab = kin->GetPhi3Lab();
            theta3Lab = kin->GetTheta3Lab();
            // Save without resolution
            theta3LabSampled = theta3Lab;
            // Apply angle resolution
            ApplyThetaRes(theta3Lab, thetaResFWHM);
            theta3CM = kin->ReconstructTheta3CMFromLab(T3Lab, theta3Lab);

            // Heavy
            theta4Lab = kin->GetTheta4Lab();
            phi4Lab = kin->GetPhi4Lab();
            T4Lab = kin->GetT4Lab();

            // Also, now convert the phi between -pi, pi as the no XS calculation, to be comparable
            phi3CM = phi3CM - M_PI;
        }
        else
        {
            // Sample kinematics generator
            kinGen->SetBeamAndExEnergies(TbeamCorr, randEx);
            weight = kinGen->Generate();
            if(neutronPS == 0 && protonPS == 0)
            {
                weight = 1;
            }
            kin = kinGen->GetBinaryKinematics();
            // Get Lorenzt vector of products
            auto LorenztVector3 = kinGen->GetLorentzVector(0);
            auto LorenztVector4 = kinGen->GetLorentzVector(1);
            // Get angles
            theta3Lab = LorenztVector3->Theta();
            phi3Lab = LorenztVector3->Phi();
            T3Lab = LorenztVector3->E() - LorenztVector3->M();
            // Save without resolution
            theta3LabSampled = theta3Lab;
            // Apply angle resolution
            ApplyThetaRes(theta3Lab, thetaResFWHM);

            theta3CMBefore = kin->ReconstructTheta3CMFromLab(T3Lab, theta3LabSampled) *
                             TMath::RadToDeg(); // this is in deg, because of xs sampling in other case
            theta3CM = kin->ReconstructTheta3CMFromLab(T3Lab, theta3Lab);
            phi3CM = phi3Lab;
            phi3CMdeg = phi3CM * TMath::RadToDeg();

            // Heavy
            theta4Lab = LorenztVector4->Theta();
            phi4Lab = LorenztVector4->Phi();
            T4Lab = LorenztVector4->E() - LorenztVector4->M();
        }
        // Fill kinematics and angles
        hKin->Fill(theta3LabSampled * TMath::RadToDeg(), T3Lab);
        hThetaCMAll->Fill(theta3CMBefore);
        hThetaLabAll->Fill(theta3Lab * TMath::RadToDeg());
        hPhiAll->Fill(phi3Lab * TMath::RadToDeg());

        // Propagate track from vertex to silicon wall using SilSpecs class
        // And using the angle with the uncertainty already in
        ROOT::Math::XYZVector dirBeamFrame {TMath::Cos(theta3Lab), TMath::Sin(theta3Lab) * TMath::Sin(phi3Lab),
                                            TMath::Sin(theta3Lab) * TMath::Cos(phi3Lab)};
        ROOT::Math::XYZVector heavyBeamFrame {TMath::Cos(theta4Lab), TMath::Sin(theta4Lab) * TMath::Sin(phi4Lab),
                                              TMath::Sin(theta4Lab) * TMath::Cos(phi4Lab)};
        // Declare beam direction
        auto beamDir {(vertex - start).Unit()};
        // Rotate to world = geometry frame
        auto dirWorldFrame {runner.RotateToWorldFrame(dirBeamFrame, beamDir)};
        auto heavyWorldFrame {runner.RotateToWorldFrame(heavyBeamFrame, beamDir)};

        // L1 condition, particles that stop in actar. Check if track stays inside
        double rangeInGas {srim->EvalRange("light", T3Lab)};
        ROOT::Math::XYZPoint finalPointGas {vertex + rangeInGas * dirWorldFrame.Unit()};
        bool isL1 {0 <= finalPointGas.X() && finalPointGas.X() <= tpc.X() && 0 <= finalPointGas.Y() &&
                   finalPointGas.Y() <= tpc.Y() && 0 <= finalPointGas.Z() && finalPointGas.Z() <= tpc.Z()};
        if(!isL1)
            continue;
        // Phi experimental cuts
        if(phi3CMdeg > 0)
            if(phi3CMdeg < phiRangePositive.first || phi3CMdeg > phiRangePositive.second)
                continue;
        if(phi3CMdeg < 0)
            if(phi3CMdeg < phiRangeNegative.first || phi3CMdeg > phiRangeNegative.second)
                continue;

        std::map<voxelKey, ActRoot::Voxel> voxelMapLight;
        std::map<voxelKey, ActRoot::Voxel> voxelMapHeavy;
        std::vector<XYZPoint> electronsLight;
        std::vector<XYZPoint> electronsHeavy;

        DivideTrackInSegments(srim, rangeInGas, dirWorldFrame, vertex, 2.0, 5, voxelMapLight, electronsLight, tpc,
                              "light");
        DivideTrackInSegments(srim, 3000, heavyWorldFrame, vertex, 2.0, 5, voxelMapHeavy, electronsHeavy, tpc);

        auto [nPadsLight, nPadsHeavy] = PadsOutExclusionZone(voxelMapLight, voxelMapHeavy, thresholdPadCharge);
        int nPadsOutExclusionZone = nPadsLight + nPadsHeavy; // same value as before
        hPads->Fill(nPadsOutExclusionZone);
        if(nPadsOutExclusionZone < em.nPadsThreshold)
            continue;

        // Cut in rp.x for the dp channel,
        if(light == "1H" && vertex.X() > rpXcut)
            continue;

        // ---- Single cluster in PAD UNITS (ix, iy, binZ), as in the analysis ----
        // The voxel positions in the map are the indices (lower edge). They are passed as they are:
        // the ActRoot fitter adds +0.5 to each coordinate itself.
        ActRoot::Cluster clusterRaw = ActRoot::Cluster();
        std::vector<ActRoot::Voxel> voxelsRaw;
        voxelsRaw.reserve(voxelMapLight.size());
        for(const auto& [key, voxel] : voxelMapLight)
            voxelsRaw.push_back(voxel);
        clusterRaw.SetVoxels(voxelsRaw);
        clusterRaw.ReFit();
        // Vertex expressed in pad units, to define the sorting direction
        XYZPoint vertexPad {vertex.X() / voxelSizeXY, vertex.Y() / voxelSizeXY, vertex.Z() / voxelSizeZ};
        auto dirRaw = clusterRaw.GetLine().GetPoint() - vertexPad;
        clusterRaw.SortAlongDir(dirRaw);

        // Last voxel in mm (voxel centre) for the border check
        const auto lastPoint = VoxelToMM(clusterRaw.GetVoxels().back().GetPosition());
        if(!IsLastVoxelFarFromBorders(lastPoint, tpc)) // Experimental cuts in x/y 
            continue;

        // Experimental cut in z: pad plane and cathode margins (z = 0 and z = tpc.Z())
        if(lastPoint.Z() < em.zMargins.pad || lastPoint.Z() > tpc.Z() - em.zMargins.cathode)
        {
            nZCut++;
            continue;
        }

        // RawTL: pad-unit line, vertex (pad units) -> last voxel (centred). Then experimental cut
        const PointF vertexPadFloat(float(vertexPad.X()), float(vertexPad.Y()), float(vertexPad.Z()));
        double rawTL = ComputeRawTL(clusterRaw, vertexPadFloat);
        if(!std::isfinite(rawTL))
        {
            nBadTL++;
            continue;
        }
        // Graphical cut on RawTL (experimental cut)
        bool cutRawTL = (rawTL >= rawTLCut.first && rawTL <= rawTLCut.second);
        hRawTL->Fill(rawTL);

        // TL: line scaled to mm, RP (vertex) -> last voxel
        const PointF vertexPointFloat(vertex.X(), vertex.Y(), vertex.Z());
        double TL = ComputeTL(clusterRaw, vertexPointFloat);
        // Guard: a NaN / non-positive TL would crash the TSpline3 in EvalEnergy
        if(!std::isfinite(TL) || TL <= 0)
        {
            if(nBadTL < 10)
                std::cout << "\n[bad TL] TL = " << TL << " | rawTL = " << rawTL
                          << " | nVoxels = " << clusterRaw.GetVoxels().size() << " | vertex = (" << vertex.X() << ", "
                          << vertex.Y() << ", " << vertex.Z() << ") | lastPoint = (" << lastPoint.X() << ", "
                          << lastPoint.Y() << ", " << lastPoint.Z() << ")\n";
            nBadTL++;
            continue;
        }
        // Compute angle with the fir to the line
        // double theta3LabFit = ComputeThetaFitted(clusterRaw, vertex, beamDir); // in rad for kinematics

        // Reconstruct Ex!
        bool isOk {true}; // no punchthrouhg
        if(isOk && cutRawTL)
        {
            double T3Rec {srim->EvalEnergy("light", TL)};
            auto ExRec {kin->ReconstructExcitationEnergy(T3Rec, theta3Lab)};
            // double ExFit = kin->ReconstructExcitationEnergy(T3Rec, theta3LabFit);
            //  Fill
            hKinRec->Fill(theta3Lab * TMath::RadToDeg(), T3Rec); // after reconstruction
            hEx->Fill(ExRec, weight);                            // To get real counts weigth * alpha
            hRP_X->Fill(vertex.X());
            hRP->Fill(vertex.X(), vertex.Y());
            hTheta3CM->Fill(theta3CMBefore); // only thetaCm that enter our cuts
            hTheta3Lab->Fill(theta3Lab * TMath::RadToDeg());
            // write to TTree
            Eex_tree = ExRec;
            // ExFitted_tree = ExFit;
            theta3CM_tree = theta3CM * TMath::RadToDeg();
            EVertex_tree = T3Rec;
            TL_tree = TL;
            RawTL_tree = rawTL;
            LastPosX_tree = lastPoint.X();
            LastPosY_tree = lastPoint.Y();
            LastPosZ_tree = lastPoint.Z();
            vertexX_tree = vertex.X();
            vertexY_tree = vertex.Y();
            nPadsOut_tree = nPadsOutExclusionZone;
            nPadsOutLight_tree = nPadsLight;
            nPadsOutHeavy_tree = nPadsHeavy;
            theta3Lab_tree = theta3Lab * TMath::RadToDeg();
            // theta3LabFitted_tree = theta3LabFit * TMath::RadToDeg();
            phi3CM_tree = phi3CM;
            theta4Lab_tree = theta4Lab;
            phi4Lab_tree = phi4Lab;
            weight_tree = weight;
            outTree->Fill();
        }
    }


    std::cout << RESET << "\nEvents rejected for invalid TL: " << nBadTL << '\n';
    std::cout << "Events rejected by z fiducial cut: " << nZCut << '\n';

    // Compute efficiency side, front and total
    auto* effCM {new TEfficiency {*hTheta3CM, *hThetaCMAll}};
    effCM->SetNameTitle("effCM", " #epsilon_{TOT} (#theta_{CM});#epsilon;#theta_{CM} [#circ]");
    auto* effLab {new TEfficiency {*hTheta3Lab, *hThetaLabAll}};
    effLab->SetNameTitle("effLab", "#epsilon_{TOT} (#theta_{Lab});#epsilon;#theta_{Lab} [#circ]");

    // SAVING
    if(!inspect)
    {
        outFile->cd();
        outTree->Write();
        effCM->Write();
        effLab->Write();
        hRP->Write("hRP");
        hRawTL->Write("hRawTL");
        outFile->Close();
        delete outFile;
        outFile = nullptr;
    }
    // Draw if not running for multiple Exs
    if(inspect)
    {
        auto* c0 {new TCanvas {"c0", "Sim inspect 0"}};
        c0->DivideSquare(6);
        c0->cd(1);
        hKin->DrawClone("colz");
        // Draw theo kin
        kinTheo->SetBeamEnergyAndEx(Tbeam, Ex);
        auto* gtheo {kinTheo->GetKinematicLine3()};
        gtheo->Draw("same");
        c0->cd(2);
        hKinRec->DrawClone("colz");
        // gtheo->Draw("l");
        c0->cd(3);
        hRP_X->DrawClone();
        c0->cd(4);
        // Fit hEx
        hEx->Fit("gaus", "", "", Ex - 1, Ex + 1);
        hEx->DrawClone();
        c0->cd(5);
        hThetaCMAll->SetTitle("All #theta_{CM}");
        hThetaCMAll->DrawClone();
        c0->cd(6);
        hTheta3CM->SetTitle("#theta_{CM} in cuts");
        hTheta3CM->DrawClone();

        auto* c1 {new TCanvas {"c1", "Sim inspect 1"}};
        c1->DivideSquare(6);
        c1->cd(1);
        hPhi3CM->DrawClone();
        c1->cd(2);
        hPhiAll->DrawClone();
        c1->cd(3);
        hPads->DrawClone();
        c1->cd(4);
        hRawTL->DrawClone();

        auto* cEff {new TCanvas {"cEff", "Eff plots"}};
        cEff->DivideSquare(7);
        cEff->cd(2);
        effCM->Draw("apl");
        cEff->cd(3);
        effLab->Draw("apl");
        cEff->cd(4);
        hThetaCMAll->DrawClone();
        cEff->cd(5);
        hTheta3CM->DrawClone();
        cEff->cd(6);
        hThetaLabAll->DrawClone();
        cEff->cd(7);
        hTheta3Lab->DrawClone();
    }

    // deleting news
    delete srim;
    if(isThereXS)
        delete xs;
}
#endif