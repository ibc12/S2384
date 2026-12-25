// Event display of one simulated 7Li(d,p) L1 event:
//   canvas cCharge: charge as in plotTPCevent (integrated charge per voxel, light + heavy) vs data-like GET readout
//                   (one voxel per pad, q = GET peak amplitude in calibrated units, threshold 60, saturation 3700,
//                   light + heavy + beam)
//   canvas cTLvis : how RawTL_vis / TL_vis are computed in do_simuL1_variants (PID variants): GET readout of the light,
//                   pads owned by beam/heavy removed, BreakChi2 beam window removed, fit, first/last visible voxel,
//                   s_first, TL_vis, TL from the RP, charge profile along the track and the event in the PID planes.
// It includes do_simuL1_variants.cxx, so every function (deposit, GET response, readout, geometry) is the same one
// used in the simulation.
//
// Usage: root -l 'PlotEventGET.cxx+(thetaCM, phiDeg, Ex, vertexX, seed, variant)'
//   thetaCM [deg], phiDeg [deg] (data convention: atan2(y, z) in the beam frame), Ex [MeV], vertexX [mm]
//   seed = 0 -> random; variant = switches of do_simuL1_variants ("baseline", "diffT", "portions,diffT", ...)
#include "do_simuL1_variants.cxx"

#include "TArrow.h"
#include "TBox.h"
#include "TGraph.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMarker.h"
#include "TPaveText.h"
#include "TStyle.h"

namespace PEG
{
// One histogram per projection, pads (x, y) and time bins (z, RebinZ = 4)
struct Proj
{
    TH2D* xy {};
    TH2D* xz {};
    TH2D* yz {};
};

Proj MakeProj(const std::string& name, const std::string& title)
{
    const int nx {int(tpc.X() / voxelSizeXY)}, ny {int(tpc.Y() / voxelSizeXY)}, nz {int(tpc.Z() / voxelSizeZ) + 1};
    Proj p;
    p.xy = new TH2D((name + "XY").c_str(), (title + " XY;X [pad];Y [pad]").c_str(), nx, 0, nx, ny, 0, ny);
    p.xz = new TH2D((name + "XZ").c_str(), (title + " XZ;X [pad];Z [time bin]").c_str(), nx, 0, nx, nz, 0, nz);
    p.yz = new TH2D((name + "YZ").c_str(), (title + " YZ;Z [time bin];Y [pad]").c_str(), nz, 0, nz, ny, 0, ny);
    for(auto* h : {p.xy, p.xz, p.yz})
    {
        h->SetDirectory(nullptr);
        h->SetStats(false);
    }
    return p;
}

// XY: charge summed over z; XZ and YZ: same convention as plotTPCevent (sum)
void Fill(Proj& p, const ActRoot::Voxel& v, double q)
{
    const auto& pos = v.GetPosition();
    p.xy->Fill(pos.X(), pos.Y(), q);
    p.xz->Fill(pos.X(), pos.Z(), q);
    p.yz->Fill(pos.Z(), pos.Y(), q);
}

// GET readout (one voxel per pad) of any fine map, without ownership or amplitude spreads
std::vector<ActRoot::Voxel> ReadoutAny(const FineMap& fm)
{
    return ReadoutLight(fm);
}

// Zoom the axes around a set of voxels
void Zoom(TH2D* h, double x0, double x1, double y0, double y1)
{
    h->GetXaxis()->SetRangeUser(std::max(0., x0), std::min(h->GetXaxis()->GetXmax(), x1));
    h->GetYaxis()->SetRangeUser(std::max(0., y0), std::min(h->GetYaxis()->GetXmax(), y1));
}
} // namespace PEG

void PlotEventGET(double thetaCM = 10, double phiDeg = 60, double Ex = 0, double vertexX = 120, int seed = 0,
                  const std::string& variant = "baseline")
{
    using namespace PEG;
    gStyle->SetOptStat(0);
    gStyle->SetPalette(kBird);
    gRandom->SetSeed(seed);
    PolyaGen().seed(seed > 0 ? seed : gRandom->Integer(4294967295u));
    gOpts = ParseOpts(variant);
    if(gOpts.diffT)
        gDiffT = std::sqrt(0.006);

    const std::string beam {"7Li"}, target {"2H"}, light {"1H"}, heavy {"8Li"};
    const double Tbeam {7 * 7.558};

    // ---- SRIM (same tables as the simulation) ----
    auto* srim {new ActPhysics::SRIM};
    std::string path {"../../../Calibrations/SRIM/"};
    std::string gas {"900mb_CF4_95-5"};
    srim->ReadTable("beam", path + beam + "_" + gas + ".txt");
    srim->ReadTable("beamMylar", path + beam + "_Mylar.txt");
    srim->ReadTable("light", path + light + "_" + gas + ".txt");
    srim->ReadTable("heavy", path + heavy + "_" + gas + ".txt");

    kCalib = CalibrateGain(srim) * kQScale;
    std::cout << "kCalib = " << kCalib << " units / (e x gain)\n";

    // ---- Kinematics: beam along X at y = 128, z = 110 mm (centre of the chamber), mean beam energy ----
    double EbeamEntrance {srim->Slow("beamMylar", Tbeam, 0.0168)};
    EbeamEntrance = srim->Slow("beam", EbeamEntrance, 60);
    const double Tvertex {srim->Slow("beam", EbeamEntrance, vertexX)};
    ActPhysics::Kinematics kin {beam, target, light, heavy, Tvertex, Ex};
    // phi of the data convention (atan2(y, z) in (-180, 180]) -> phi of Kinematics ([0, 2pi), same atan2(y, z))
    double phiRad {phiDeg * TMath::DegToRad()};
    if(phiRad < 0)
        phiRad += TMath::TwoPi();
    kin.ComputeRecoilKinematics(thetaCM * TMath::DegToRad(), phiRad);
    const double th3 {kin.GetTheta3Lab()}, ph3 {kin.GetPhi3Lab()}, T3 {kin.GetT3Lab()};
    const double th4 {kin.GetTheta4Lab()}, ph4 {kin.GetPhi4Lab()}, T4 {kin.GetT4Lab()};
    XYZVector beamDir {1, 0, 0};
    XYZPoint start {0, 128, 110};
    XYZPoint vertex {vertexX, 128, 110};
    XYZVector dirLight {std::cos(th3), std::sin(th3) * std::sin(ph3), std::sin(th3) * std::cos(ph3)};
    XYZVector dirHeavy {std::cos(th4), std::sin(th4) * std::sin(ph4), std::sin(th4) * std::cos(ph4)};
    const double range {srim->EvalRange("light", T3)};
    std::cout << "theta3Lab = " << th3 * TMath::RadToDeg() << " deg, T3 = " << T3 << " MeV, range = " << range
              << " mm; theta4Lab = " << th4 * TMath::RadToDeg() << " deg, T4 = " << T4 << " MeV\n";

    // ---- Deposit (same calls as do_simuL1_variants) ----
    std::map<voxelKey, ActRoot::Voxel> vmLight, vmHeavy, vmBeam;
    std::vector<XYZPoint> eLight, eHeavy;
    FineMap fineLight, fineHeavy, fineBeam;
    DivideTrackInSegments(srim, range, dirLight, vertex, 2.0, 5, vmLight, eLight, tpc, "light", &fineLight);
    if(gOpts.heavyE)
        DepositTrackE(srim, "heavy", T4, 1000, dirHeavy, vertex, 2.0, 5, vmHeavy, tpc, &fineHeavy);
    else
        DivideTrackInSegments(srim, 3000, dirHeavy, vertex, 2.0, 5, vmHeavy, eHeavy, tpc, "heavy", &fineHeavy);
    DepositTrackE(srim, "beam", EbeamEntrance, vertexX, beamDir, start, 2.0, 5, vmBeam, tpc, &fineBeam);

    // =====================================================================
    // 1) Integrated charge (as plotTPCevent / baseline) vs GET readout
    // =====================================================================
    auto pInt {MakeProj("hInt", "Carga integrada por voxel (luz + pesado) #times kCalib")};
    for(const auto* vm : {&vmLight, &vmHeavy})
        for(const auto& [k, v] : *vm)
            Fill(pInt, v, v.GetCharge() * kCalib);

    auto pGET {MakeProj("hGET", "GET: 1 voxel/pad, amplitud, umbral 60 (luz + pesado + haz)")};
    auto getLight {ReadoutAny(fineLight)}, getHeavy {ReadoutAny(fineHeavy)}, getBeam {ReadoutAny(fineBeam)};
    for(const auto* vv : {&getLight, &getHeavy, &getBeam})
        for(const auto& v : *vv)
            Fill(pGET, v, v.GetCharge());

    auto* cCharge {new TCanvas("cCharge", "Carga integrada vs lectura GET", 1700, 900)};
    cCharge->Divide(3, 2);
    int ip {1};
    for(auto* p : {&pInt, &pGET})
        for(auto* h : {p->xy, p->xz, p->yz})
        {
            cCharge->cd(ip++);
            gPad->SetRightMargin(0.14);
            h->Draw("colz");
        }

    // =====================================================================
    // 2) TL_vis construction (identical to the PID block of do_simuL1_variants)
    // =====================================================================
    // baseline cluster (integrated voxels of the light) -> TL and RawTL from the RP
    std::vector<ActRoot::Voxel> voxelsRaw;
    for(const auto& [k, v] : vmLight)
        voxelsRaw.push_back(v);
    ActRoot::Cluster clRaw;
    clRaw.SetVoxels(voxelsRaw);
    clRaw.ReFit();
    XYZPoint vertexPad {vertex.X() / voxelSizeXY, vertex.Y() / voxelSizeXY, vertex.Z() / voxelSizeZ};
    clRaw.SortAlongDir(clRaw.GetLine().GetPoint() - vertexPad);
    const PointF vpF(vertexPad.X(), vertexPad.Y(), vertexPad.Z());
    const double rawTL {ComputeRawTL(clRaw, vpF)};
    const double TL {ComputeTL(clRaw, PointF(vertex.X(), vertex.Y(), vertex.Z()))};

    // visible cluster
    std::map<std::pair<int, int>, double> other;
    for(const auto* fm : {&fineHeavy, &fineBeam})
        for(const auto& [key, q] : *fm)
            other[{std::get<0>(key), std::get<1>(key)}] += q;
    auto visAll {ReadoutLight(fineLight, &other, std::max(0., gRandom->Gaus(1, kTrackAmpSpread)), kPadAmpSpread)};
    auto lightAll {ReadoutLight(fineLight)}; // without ownership, to show what is lost
    XYZPoint gBeam {start + beamDir * (2.5 * voxelSizeXY / beamDir.X())};
    const double yG {gBeam.Y() / voxelSizeXY}, zG {gBeam.Z() / voxelSizeZ};
    std::vector<ActRoot::Voxel> vis, inWindow;
    for(const auto& v : visAll)
    {
        const auto& pv = v.GetPosition();
        bool inBeam {std::abs(pv.Y() + 0.5 - yG) < 2.5 && std::abs(pv.Z() + 0.5 - zG) < 5};
        (inBeam ? inWindow : vis).push_back(v);
    }
    std::set<std::pair<int, int>> visPads;
    for(const auto& v : visAll)
        visPads.insert({int(v.GetPosition().X()), int(v.GetPosition().Y())});
    std::vector<ActRoot::Voxel> owned; // light pads given to the beam / heavy, or below 60 after the amplitude spread
    for(const auto& v : lightAll)
        if(!visPads.count({int(v.GetPosition().X()), int(v.GetPosition().Y())}))
            owned.push_back(v);
    if(vis.size() < 3)
    {
        std::cout << "Fewer than 3 visible voxels: no TL_vis for this event\n";
        return;
    }
    ActRoot::Cluster cv;
    cv.SetVoxels(vis);
    cv.ReFit();
    cv.SortAlongDir(cv.GetLine().GetPoint() - vertexPad);
    const auto& vv {cv.GetVoxels()};
    auto first {vv.front().GetPosition()};
    auto last {vv.back().GetPosition()};
    auto lineRaw {cv.GetLine()};
    const auto pFirst {lineRaw.ProjectionPointOnLine(VoxelCentrePad(first))};
    const auto pLast {lineRaw.ProjectionPointOnLine(VoxelCentrePad(last))};
    const auto pRP {lineRaw.ProjectionPointOnLine(vpF)};
    const double rawTLvis {(pFirst - pLast).R()};
    auto lineMM {cv.GetLine()};
    lineMM.Scale(voxelSizeXY, voxelSizeZ);
    const double TLvis {(lineMM.ProjectionPointOnLine(VoxelToMM(first)) - lineMM.ProjectionPointOnLine(VoxelToMM(last)))
                            .R()};
    const double sFirst {(lineMM.ProjectionPointOnLine(PointF(vertex.X(), vertex.Y(), vertex.Z())) -
                          lineMM.ProjectionPointOnLine(VoxelToMM(first)))
                             .R()};
    XYZVector u {FittedDirMM(cv, vertex)};
    const double eps {std::asin(std::min(1., std::abs(u.Z()))) * TMath::RadToDeg()};
    double Qtot {};
    for(const auto& v : vv)
        Qtot += v.GetCharge();

    // cuts
    TCutG* cut2D {};
    {
        TFile f("../../../PostAnalysis/Cuts/pid_p_l1_7Li.root");
        if(auto* c = f.Get<TCutG>("CUTG"))
            cut2D = (TCutG*)c->Clone("cut2D");
    }
    const std::vector<double> epsEdges {0, 20, 40, 50, 60};
    std::vector<TCutG*> tlCuts;
    for(int i = 0; i < 4; i++)
    {
        TFile f(TString::Format("../../../Macros/Charge Profile/Cuts/TLvis/tlvis_p_eps%d.root", i));
        if(auto* c = f.Get<TCutG>("CUTG"))
            tlCuts.push_back((TCutG*)c->Clone(TString::Format("tlcut%d", i)));
    }
    int iEps {-1};
    for(int i = 0; i < 4; i++)
        if(eps >= epsEdges[i] && eps < epsEdges[i + 1])
            iEps = i;
    const bool in2D {cut2D && cut2D->IsInside(rawTLvis, Qtot)};
    const bool inTL {iEps >= 0 && iEps < (int)tlCuts.size() && tlCuts[iEps]->IsInside(TLvis, Qtot)};
    const bool in1D {cut2D && rawTL >= TMath::MinElement(cut2D->GetN(), cut2D->GetX()) &&
                     rawTL <= TMath::MaxElement(cut2D->GetN(), cut2D->GetX())};

    std::cout << "---------------------------------------------\n"
              << "RawTL (baseline, from RP)    = " << rawTL << " pads   (1D cut [16.9, 80.0]: " << (in1D ? "in" : "out")
              << ")\n"
              << "TL    (baseline, from RP)    = " << TL << " mm\n"
              << "RawTL_vis (first -> last)    = " << rawTLvis << " pads\n"
              << "TL_vis    (first -> last)    = " << TLvis << " mm\n"
              << "s_first   (RP -> first vis.) = " << sFirst << " mm\n"
              << "eps = " << eps << " deg, Qtot = " << Qtot << " units\n"
              << "Official 2D cut: " << (in2D ? "INSIDE" : "outside") << " ; TL_vis cut (|eps| class " << iEps
              << "): " << (inTL ? "INSIDE" : "outside") << '\n'
              << "Visible voxels: " << vis.size() << ", removed by the BreakChi2 window: " << inWindow.size()
              << ", light pads owned by beam/heavy: " << owned.size() << '\n';

    // ---- histograms of the visible cluster ----
    auto pVis {MakeProj("hVis", "Cluster visible de la luz (GET)")};
    for(const auto& v : vis)
        Fill(pVis, v, v.GetCharge());
    auto pBg {MakeProj("hBg", "haz + pesado (GET)")};
    for(const auto* vv2 : {&getHeavy, &getBeam})
        for(const auto& v : *vv2)
            Fill(pBg, v, v.GetCharge());

    // zoom around the light track
    double xmin {1e9}, xmax {-1e9}, ymin {1e9}, ymax {-1e9}, zmin {1e9}, zmax {-1e9};
    for(const auto* vs : {&vis, &inWindow, &owned})
        for(const auto& v : *vs)
        {
            const auto& p = v.GetPosition();
            xmin = std::min<double>(xmin, p.X());
            xmax = std::max<double>(xmax, p.X());
            ymin = std::min<double>(ymin, p.Y());
            ymax = std::max<double>(ymax, p.Y());
            zmin = std::min<double>(zmin, p.Z());
            zmax = std::max<double>(zmax, p.Z());
        }
    xmin = std::min(xmin, vertexPad.X());
    xmax = std::max(xmax, vertexPad.X());
    ymin = std::min({ymin, vertexPad.Y(), yG - 3});
    ymax = std::max({ymax, vertexPad.Y(), yG + 3});
    zmin = std::min({zmin, vertexPad.Z(), zG - 6});
    zmax = std::max({zmax, vertexPad.Z(), zG + 6});
    const double m {6};

    auto* cT {new TCanvas("cTLvis", "Calculo de TL_vis en la simulacion", 1700, 950)};
    cT->Divide(2, 2);

    // helper to draw the construction in a 2D projection: a = 0 (X), 1 (Y), 2 (Z) for the horizontal and vertical
    auto drawConstruction = [&](TH2D* h, TH2D* hbg, int ah, int av, double h0, double h1, double v0, double v1)
    {
        auto comp = [](const ROOT::Math::XYZPointF& p, int a) -> double
        { return a == 0 ? p.X() : (a == 1 ? p.Y() : p.Z()); };
        auto compD = [](const XYZPoint& p, int a) -> double { return a == 0 ? p.X() : (a == 1 ? p.Y() : p.Z()); };
        Zoom(h, h0 - m, h1 + m, v0 - m, v1 + m);
        gPad->SetRightMargin(0.14);
        h->Draw("colz");
        hbg->SetLineColor(kGray + 1);
        Zoom(hbg, h0 - m, h1 + m, v0 - m, v1 + m);
        hbg->Draw("box same");
        // BreakChi2 beam window (only where it is a band in this projection)
        if(ah == 0 && av != 0)
        {
            double c {av == 1 ? yG : zG}, w {av == 1 ? 2.5 : 5.};
            auto* b {new TBox(std::max(0., h0 - m), c - w - 0.5, h1 + m, c + w - 0.5)};
            b->SetFillColorAlpha(kOrange, 0.18);
            b->SetLineColor(kOrange + 1);
            b->Draw("l");
        }
        // removed voxels
        auto* gW {new TGraph};
        for(const auto& v : inWindow)
            gW->AddPoint(comp(v.GetPosition(), ah) + 0.5, comp(v.GetPosition(), av) + 0.5);
        gW->SetMarkerStyle(5);
        gW->SetMarkerSize(1.1);
        gW->SetMarkerColor(kOrange + 7);
        if(gW->GetN())
            gW->Draw("p");
        auto* gO {new TGraph};
        for(const auto& v : owned)
            gO->AddPoint(comp(v.GetPosition(), ah) + 0.5, comp(v.GetPosition(), av) + 0.5);
        gO->SetMarkerStyle(25);
        gO->SetMarkerSize(1.0);
        gO->SetMarkerColor(kGray + 2);
        if(gO->GetN())
            gO->Draw("p");
        // fitted line (drawn on the voxel centres: +0.5) from the RP projection to beyond the last voxel
        auto P = [&](const ROOT::Math::XYZPointF& p, int a) { return comp(p, a) + 0.5; }; // line fitted on voxel indices
        auto* lFit {new TLine(P(pRP, ah), P(pRP, av), P(pLast, ah), P(pLast, av))};
        lFit->SetLineStyle(2);
        lFit->SetLineColor(kBlack);
        lFit->Draw();
        // s_first: RP -> first visible
        auto* aS {new TArrow(P(pRP, ah), P(pRP, av), P(pFirst, ah), P(pFirst, av), 0.012, "<|>")};
        aS->SetLineColor(kOrange + 7);
        aS->SetFillColor(kOrange + 7);
        aS->SetLineWidth(3);
        aS->Draw();
        // TL_vis: first -> last
        auto* aT {new TArrow(P(pFirst, ah), P(pFirst, av), P(pLast, ah), P(pLast, av), 0.012, "<|>")};
        aT->SetLineColor(kRed + 1);
        aT->SetFillColor(kRed + 1);
        aT->SetLineWidth(3);
        aT->Draw();
        auto* mRP {new TMarker(compD(vertexPad, ah), compD(vertexPad, av), 29)};
        mRP->SetMarkerColor(kMagenta + 1);
        mRP->SetMarkerSize(2.2);
        mRP->Draw();
        auto* mF {new TMarker(comp(first, ah) + 0.5, comp(first, av) + 0.5, 20)};
        mF->SetMarkerColor(kGreen + 2);
        mF->SetMarkerSize(1.5);
        mF->Draw();
        auto* mL {new TMarker(comp(last, ah) + 0.5, comp(last, av) + 0.5, 20)};
        mL->SetMarkerColor(kRed + 1);
        mL->SetMarkerSize(1.5);
        mL->Draw();
        return std::make_tuple(gW, gO, aS, aT, mRP, mF, mL);
    };

    cT->cd(1);
    auto [gW, gO, aS, aT, mRP, mF, mL] = drawConstruction(pVis.xy, pBg.xy, 0, 1, xmin, xmax, ymin, ymax);
    auto* leg {new TLegend(0.48, 0.6, 0.85, 0.89)};
    leg->SetFillStyle(1001);
    leg->SetTextSize(0.028);
    leg->AddEntry(mRP, "RP (vertice)", "p");
    leg->AddEntry(mF, "primer voxel visible", "p");
    leg->AddEntry(mL, "ultimo voxel", "p");
    leg->AddEntry(aS, TString::Format("s_{first} = %.1f mm", sFirst), "l");
    leg->AddEntry(aT, TString::Format("TL_{vis} = %.1f mm (RawTL_{vis} = %.1f pads)", TLvis, rawTLvis), "l");
    leg->AddEntry(gW, "quitado: ventana del haz (BreakChi2)", "p");
    leg->AddEntry(gO, "quitado: pad del haz/pesado o bajo umbral", "p");
    leg->Draw();
    cT->cd(2);
    drawConstruction(pVis.xz, pBg.xz, 0, 2, xmin, xmax, zmin, zmax);

    // ---- charge profile along the fitted line, s = 0 at the RP ----
    cT->cd(3);
    const XYZVector uL {lineMM.GetDirection().Unit()};
    const XYZPoint p0 {lineMM.GetPoint().X(), lineMM.GetPoint().Y(), lineMM.GetPoint().Z()};
    auto sOf = [&](const XYZPoint& p) { return (p - p0).Dot(uL); };
    const double sRP {sOf(vertex)};
    double sgn {sOf(XYZPoint(VoxelToMM(last).X(), VoxelToMM(last).Y(), VoxelToMM(last).Z())) > sRP ? 1. : -1.};
    const double sMax {TL + 15};
    auto* hProfInt {new TH1D("hProfInt", "Perfil de carga a lo largo de la traza;s desde el RP [mm];carga [u. calibradas]",
                             int(sMax / 2), -5, sMax)};
    auto* hProfGET {(TH1D*)hProfInt->Clone("hProfGET")};
    auto* hProfVis {(TH1D*)hProfInt->Clone("hProfVis")};
    for(auto* h : {hProfInt, hProfGET, hProfVis})
        h->SetDirectory(nullptr);
    for(const auto& [k, v] : vmLight)
    {
        auto q {VoxelToMM(v.GetPosition())};
        hProfInt->Fill(sgn * (sOf(XYZPoint(q.X(), q.Y(), q.Z())) - sRP), v.GetCharge() * kCalib);
    }
    for(const auto& v : lightAll)
    {
        auto q {VoxelToMM(v.GetPosition())};
        hProfGET->Fill(sgn * (sOf(XYZPoint(q.X(), q.Y(), q.Z())) - sRP), v.GetCharge());
    }
    for(const auto& v : vis)
    {
        auto q {VoxelToMM(v.GetPosition())};
        hProfVis->Fill(sgn * (sOf(XYZPoint(q.X(), q.Y(), q.Z())) - sRP), v.GetCharge());
    }
    hProfInt->SetLineColor(kGray + 2);
    hProfInt->SetLineWidth(2);
    hProfGET->SetLineColor(kAzure + 1);
    hProfGET->SetLineWidth(2);
    hProfVis->SetFillColorAlpha(kRed + 1, 0.3);
    hProfVis->SetLineColor(kRed + 1);
    double ymaxP {std::max({hProfInt->GetMaximum(), hProfGET->GetMaximum(), hProfVis->GetMaximum()}) * 1.25};
    hProfInt->SetMaximum(ymaxP);
    hProfInt->SetMinimum(0);
    hProfInt->Draw("hist");
    hProfGET->Draw("hist same");
    hProfVis->Draw("hist same");
    auto vline = [&](double x, int col, int style)
    {
        auto* l {new TLine(x, 0, x, ymaxP)};
        l->SetLineColor(col);
        l->SetLineStyle(style);
        l->SetLineWidth(2);
        l->Draw();
    };
    vline(0, kMagenta + 1, 1);
    vline(sFirst, kGreen + 2, 2);
    vline(sFirst + TLvis, kRed + 1, 2);
    vline(TL, kBlack, 3);
    auto* legP {new TLegend(0.12, 0.62, 0.55, 0.88)};
    legP->SetTextSize(0.028);
    legP->AddEntry(hProfInt, "carga integrada por voxel (como en la base)", "l");
    legP->AddEntry(hProfGET, "GET: amplitud, 1 voxel/pad (luz)", "l");
    legP->AddEntry(hProfVis, "cluster visible (sin haz ni ventana)", "f");
    legP->AddEntry((TObject*)nullptr, TString::Format("RP = 0; s_{first} = %.1f; TL_{vis} = %.1f; TL = %.1f mm", sFirst,
                                                      TLvis, TL),
                   "");
    legP->Draw();

    // ---- PID planes ----
    auto* pad4 {cT->cd(4)};
    pad4->Divide(2, 1);
    pad4->cd(1);
    auto* fr1 {gPad->DrawFrame(0, 0, 110, 1.4e5, "Corte oficial 2D;RawTL_{vis} [pads];Q_{tot} [u. calibradas]")};
    (void)fr1;
    if(cut2D)
    {
        cut2D->SetLineColor(kBlue + 1);
        cut2D->SetLineWidth(2);
        cut2D->Draw("l");
    }
    auto* mE1 {new TMarker(rawTLvis, Qtot, 29)};
    mE1->SetMarkerColor(in2D ? kGreen + 2 : kRed + 1);
    mE1->SetMarkerSize(2.5);
    mE1->Draw();
    auto* mE1b {new TMarker(rawTL, Qtot, 30)};
    mE1b->SetMarkerColor(kGray + 2);
    mE1b->SetMarkerSize(2.2);
    mE1b->Draw();
    auto* t1 {new TLatex(5, 1.3e5, in2D ? "dentro" : "fuera")};
    t1->SetTextColor(in2D ? kGreen + 2 : kRed + 1);
    t1->SetTextSize(0.06);
    t1->Draw();
    auto* l1 {new TLegend(0.4, 0.14, 0.88, 0.3)};
    l1->SetTextSize(0.04);
    l1->AddEntry(mE1, "(RawTL_{vis}, Q_{tot})", "p");
    l1->AddEntry(mE1b, "(RawTL desde RP, Q_{tot})", "p");
    l1->Draw();
    pad4->cd(2);
    gPad->DrawFrame(0, 0, 220, 1.4e5,
                    TString::Format("Corte TL_{vis}, |#varepsilon| = %.1f#circ;TL_{vis} [mm];Q_{tot} [u. calibradas]", eps));
    for(int i = 0; i < (int)tlCuts.size(); i++)
    {
        tlCuts[i]->SetLineColor(i == iEps ? kRed + 1 : kGray);
        tlCuts[i]->SetLineWidth(i == iEps ? 2 : 1);
        tlCuts[i]->Draw("l");
    }
    auto* mE2 {new TMarker(TLvis, Qtot, 29)};
    mE2->SetMarkerColor(inTL ? kGreen + 2 : kRed + 1);
    mE2->SetMarkerSize(2.5);
    mE2->Draw();
    auto* t2 {new TLatex(10, 1.3e5, iEps < 0 ? "|#varepsilon| #geq 60#circ: rechazado" : (inTL ? "dentro" : "fuera"))};
    t2->SetTextColor(inTL ? kGreen + 2 : kRed + 1);
    t2->SetTextSize(0.06);
    t2->Draw();

    cCharge->SaveAs("./Outputs/analysis/event_charge_vs_GET.png");
    cT->SaveAs("./Outputs/analysis/event_TLvis.png");
}
