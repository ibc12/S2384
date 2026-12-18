// =============================================================================
// Step4_AlternativeProfile.cxx
// -----------------------------------------------------------------------------
// Proposal of an alternative way to build the charge profile (NO change to the
// ActRoot classes, everything is done here / in ChargeProfileUtils.h).
//
// ActRoot method: each voxel (one per pad, z = PEAK TIME quantised to 2.84 mm)
//   is split in 3x3x3 points that are projected on the 3D line, bin width
//   ~ pad * max|u| -> for inclined tracks the voxels are aliased between the
//   2 mm pad pitch and the 2.84 mm z quantisation -> sawtooth.
// Pad-column method: the position along the track is taken ONLY from the (x,y)
//   centre of the pad (z of a peak-time is not reliable) and the pad charge is
//   spread uniformly over the 3D length of track that crosses a pad column,
//   L = 2 mm / max(|ux|,|uy|), with exact overlap with 1 mm bins (charge / mm).
//   Optionally, the pad charge is corrected for the GET ballistic deficit
//   D(dT), dT = L |uz| / v_drift.
//
//  1) Gallery of profiles (ActRoot vs pad column) with their SRIM fits
//  2) roughness, chi2 and fitted sigma vs eps for both methods
//  3) shape PID: chi2(d) - chi2(p) separation
//  4) Charge PID variable Q/E_p,vis vs eps with and without the deficit correction
// Input : ./Outputs/L1_skim_7Li_F.root (CP::kSkimFile), ./Outputs/step2_fits.root
// Output: ./Outputs/step4_*.png
// =============================================================================
#include "ActMergerData.h"

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TProfile.h"
#include "TStyle.h"
#include "TTree.h"

#include <iostream>

#include "../../PrettyStyle.C"
#include "ChargeProfileUtils.h"

TGraph* ModelGraph(const CP::BraggModel& m, const CP::FitResult& f, double xmin, double xmax)
{
    auto* g = new TGraph();
    for(double x = xmin; x <= xmax; x += 0.1)
        g->AddPoint(x, m.Eval(x, f.A, f.R, f.sigma));
    return g;
}

void Step4_AlternativeProfile()
{
    PrettyStyle(false, true);
    TFile fin(CP::kSkimFile);
    auto* t = (TTree*)fin.Get("L1");
    ActRoot::MergerData* m = nullptr;
    std::vector<float>*vx = 0, *vy = 0, *vz = 0, *vzf = 0, *vq = 0, *lp = 0, *ld = 0;
    std::vector<bool>* vs = 0;
    bool inP, inD;
    t->SetBranchAddress("MergerData", &m);
    t->SetBranchAddress("vx", &vx);
    t->SetBranchAddress("vy", &vy);
    t->SetBranchAddress("vz", &vz);
    t->SetBranchAddress("vzf", &vzf);
    t->SetBranchAddress("vq", &vq);
    t->SetBranchAddress("vsat", &vs);
    t->SetBranchAddress("linePoint", &lp);
    t->SetBranchAddress("lineDir", &ld);
    t->SetBranchAddress("inP", &inP);
    t->SetBranchAddress("inD", &inD);

    CP::ExCalculator exc;
    CP::BraggModel modelP(exc.GetSRIM(), "p");
    CP::GETResponse get;

    // ------------------------------------------------------------ 1) gallery
    std::vector<double> exEps {5, 25, 40, 50, 60, 68};
    auto* c1 = new TCanvas("c1", "gallery", 1600, 1000);
    c1->Divide(3, 2);
    size_t found = 0;
    std::vector<bool> done(exEps.size(), false);
    for(Long64_t i = 0; i < t->GetEntries() && found < exEps.size(); i++)
    {
        t->GetEntry(i);
        if(!inP || vx->size() < 5 || m->fLight.fTL < 90 || m->fLight.fTL > 130)
            continue;
        auto tr = CP::BuildTrack(*m, *vx, *vy, *vz, *vq, *vs, *lp, *ld);
        for(size_t k = 0; k < exEps.size(); k++)
        {
            if(done[k] || std::abs(tr.eps - exEps[k]) > 1.5)
                continue;
            done[k] = true;
            found++;
            auto* hA = new TH1D(CP::ActRootProfile(tr, TString::Format("gA%zu", k).Data()));
            auto* hP = new TH1D(CP::PadColumnProfile(tr, 1.0, nullptr, TString::Format("gP%zu", k).Data()));
            auto trF = CP::BuildTrack(*m, *vx, *vy, *vz, *vq, *vs, *lp, *ld, vzf);
            auto* hF = new TH1D(CP::ActRootProfile(trF, TString::Format("gF%zu", k).Data()));
            hF->Scale(1. / hF->GetMaximum());
            hF->SetLineColor(kMagenta + 2);
            hF->SetLineStyle(1);
            hF->SetLineWidth(1);
            auto fA = CP::FitProfile(*hA, modelP, m->fLight.fTL);
            auto fP = CP::FitProfile(*hP, modelP, m->fLight.fTL);
            // normalise both to the same maximum for display
            double sA = 1. / hA->GetMaximum(), sP = 1. / hP->GetMaximum();
            hA->Scale(sA);
            hP->Scale(sP);
            fA.A *= sA;
            fP.A *= sP;
            c1->cd(k + 1);
            hA->SetTitle(TString::Format("#varepsilon = %.1f#circ (#phi = %.0f#circ);s [mm];Q / Q_{max}", tr.eps,
                                         m->fPhiLight));
            hA->SetLineColor(kGray + 1);
            hA->SetFillColorAlpha(kGray, 0.35);
            hA->GetXaxis()->SetRangeUser(-5, m->fLight.fTL + 25);
            hA->SetMaximum(1.25);
            hA->SetMinimum(0);
            hA->Draw("hist");
            hP->SetLineColor(kAzure + 2);
            hP->SetLineWidth(2);
            hF->Draw("hist same");
            hP->Draw("hist same");
            auto* gA = ModelGraph(modelP, fA, fA.sMin, fA.sMax);
            auto* gP = ModelGraph(modelP, fP, fP.sMin, fP.sMax);
            gA->SetLineColor(kRed + 1);
            gA->SetLineWidth(2);
            gP->SetLineColor(kOrange + 7);
            gP->SetLineWidth(2);
            gP->SetLineStyle(2);
            gA->Draw("l same");
            gP->Draw("l same");
            auto* l = new TLegend(0.14, 0.62, 0.6, 0.9);
            l->SetTextSize(0.032);
            l->AddEntry(hA, TString::Format("ActRoot (rough. %.1f)", fA.roughness), "f");
            l->AddEntry(hF, TString::Format("ActRoot, fine z (rough. %.1f)", CP::Roughness(*hF)), "l");
            l->AddEntry(hP, TString::Format("Pad column (rough. %.1f)", fP.roughness), "l");
            l->AddEntry(gA, TString::Format("SRIM fit AR: R_{1/2}=%.1f, #sigma=%.1f", fA.rHalf, fA.sigma), "l");
            l->AddEntry(gP, TString::Format("SRIM fit PC: R_{1/2}=%.1f, #sigma=%.1f", fP.rHalf, fP.sigma), "l");
            l->Draw();
            auto* tl = new TLatex();
            tl->SetNDC();
            tl->SetTextSize(0.035);
            tl->DrawLatex(0.15, 0.55, TString::Format("TL = %.1f mm", m->fLight.fTL));
            break;
        }
    }
    c1->SaveAs("./Outputs/step4_gallery.png");

    // ------------------------------------------------------------ 2) vs eps
    TFile ff("./Outputs/step2_fits.root");
    auto* tf = (TTree*)ff.Get("Fits");
    auto* c2 = new TCanvas("c2", "vs eps", 1500, 500);
    c2->Divide(3, 1);
    struct V
    {
        std::string var, title;
        double lo, hi;
    };
    std::vector<V> vars {{"rough", "Roughness", 0, 12}, {"chi2", "#chi^{2}_{norm} (p hypothesis)", 0, 0.35},
                         {"sig", "#sigma_{fit} [mm]", 0, 8}};
    for(size_t k = 0; k < vars.size(); k++)
    {
        c2->cd(k + 1);
        auto* pA = new TProfile(TString::Format("pA%zu", k), TString::Format(";#varepsilon [#circ];%s", vars[k].title.c_str()),
                                15, 0, 75);
        auto* pP = new TProfile(TString::Format("pP%zu", k), "", 15, 0, 75);
        auto* pF = new TProfile(TString::Format("pF%zu", k), "", 15, 0, 75);
        tf->Draw(TString::Format("%s_ARF:eps>>pF%zu", vars[k].var.c_str(), k), "inP && ok_ARF", "goff prof");
        pF->SetMarkerStyle(22);
        pF->SetMarkerColor(kMagenta + 2);
        pF->SetLineColor(kMagenta + 2);
        tf->Draw(TString::Format("%s_AR:eps>>pA%zu", vars[k].var.c_str(), k), "inP && ok_AR", "goff prof");
        tf->Draw(TString::Format("%s_PC:eps>>pP%zu", vars[k].var.c_str(), k), "inP && ok_PC", "goff prof");
        pA->SetMinimum(vars[k].lo);
        pA->SetMaximum(vars[k].hi);
        pA->SetMarkerStyle(20);
        pA->SetMarkerColor(kGray + 2);
        pA->SetLineColor(kGray + 2);
        pP->SetMarkerStyle(21);
        pP->SetMarkerColor(kAzure + 2);
        pP->SetLineColor(kAzure + 2);
        pA->Draw();
        pP->Draw("same");
        pF->Draw("same");
        if(k == 0)
        {
            auto* l = new TLegend(0.18, 0.7, 0.6, 0.9);
            l->AddEntry(pA, "ActRoot profile", "lp");
            l->AddEntry(pF, "ActRoot profile, fine z", "lp");
            l->AddEntry(pP, "Pad-column profile", "lp");
            l->Draw();
        }
    }
    c2->SaveAs("./Outputs/step4_quality_vs_eps.png");

    // ------------------------------------------------------------ 3) shape PID
    auto* c3 = new TCanvas("c3", "shape PID", 1800, 600);
    c3->Divide(3, 1);
    const char* tags[3] {"AR", "ARF", "PC"};
    const char* names[3] {"ActRoot", "ActRoot fine-z", "Pad-column"};
    for(int k = 0; k < 3; k++)
    {
        c3->cd(k + 1);
        const char* tag = tags[k];
        auto* hp = new TH1D(TString::Format("hsp%d", k),
                            TString::Format("%s profile, #varepsilon<30#circ;(#chi^{2}_{d}-#chi^{2}_{p})/(#chi^{2}_{d}+#chi^{2}_{p});Normalised",
                                            names[k]),
                            100, -1, 1);
        auto* hd = (TH1D*)hp->Clone(TString::Format("hsd%d", k));
        tf->Draw(TString::Format("(chi2D_%s-chi2_%s)/(chi2D_%s+chi2_%s)>>hsp%d", tag, tag, tag, tag, k),
                 TString::Format("inP && eps<30 && ok_%s", tag), "goff");
        tf->Draw(TString::Format("(chi2D_%s-chi2_%s)/(chi2D_%s+chi2_%s)>>hsd%d", tag, tag, tag, tag, k),
                 TString::Format("inD && eps<30 && ok_%s", tag), "goff");
        hp->Scale(1. / hp->Integral());
        hd->Scale(1. / hd->Integral());
        hp->SetLineColor(kBlue + 1);
        hd->SetLineColor(kRed + 1);
        hp->SetLineWidth(2);
        hd->SetLineWidth(2);
        hp->SetMaximum(1.2 * std::max(hp->GetMaximum(), hd->GetMaximum()));
        hp->Draw("hist");
        hd->Draw("hist same");
        auto* l = new TLegend(0.15, 0.75, 0.45, 0.9);
        l->AddEntry(hp, "Q-PID p cut", "l");
        l->AddEntry(hd, "Q-PID d cut", "l");
        l->Draw();
    }
    c3->SaveAs("./Outputs/step4_shapePID.png");

    // ------------------------------------------------------------ 4) charge PID with deficit correction
    ActPhysics::SRIM* srim = exc.GetSRIM();
    auto* hQ = new TH2D("hQ", "Q_{total} (ActRoot);#varepsilon [#circ];Q / E_{vis,p}(TL) [au/MeV]", 15, 0, 75, 120, 0, 120000);
    auto* hQc = new TH2D("hQc", "Q corrected for GET deficit;#varepsilon [#circ];Q_{corr} / E_{vis,p}(TL) [au/MeV]", 15, 0,
                         75, 120, 0, 120000);
    double TL, Qtot, Qcorr, eps, sFirst;
    bool p, d;
    tf->SetBranchAddress("TL", &TL);
    tf->SetBranchAddress("Qtot", &Qtot);
    tf->SetBranchAddress("Qcorr", &Qcorr);
    tf->SetBranchAddress("eps", &eps);
    tf->SetBranchAddress("sFirst", &sFirst);
    tf->SetBranchAddress("inP", &p);
    tf->SetBranchAddress("inD", &d);
    for(Long64_t i = 0; i < tf->GetEntries(); i++)
    {
        tf->GetEntry(i);
        if(TL < 30 || TL > 200)
            continue;
        double E = srim->EvalEnergy("p", std::max(0., TL - std::max(0., sFirst)));
        if(E < 0.5)
            continue;
        hQ->Fill(eps, Qtot / E);
        hQc->Fill(eps, Qcorr / E);
    }
    auto* c4 = new TCanvas("c4", "Q PID", 1500, 600);
    c4->Divide(2, 1);
    c4->cd(1);
    hQ->Draw("colz");
    c4->cd(2);
    hQc->Draw("colz");
    c4->SaveAs("./Outputs/step4_chargePID_deficitCorr.png");

    // peak positions per eps slice (p and d) for both
    std::cout << "\n eps   | p peak Q/E  d peak Q/E  (ActRoot Q) | p peak  d peak (deficit-corrected)\n";
    for(int b = 1; b <= 15; b++)
    {
        std::cout << std::setw(4) << hQ->GetXaxis()->GetBinLowEdge(b) << "-" << hQ->GetXaxis()->GetBinUpEdge(b) << " | ";
        for(auto* h : {hQ, hQc})
        {
            auto* py = h->ProjectionY("py", b, b);
            // proton window 35k-70k, deuteron 70k-110k at small eps; take max in each
            py->GetXaxis()->SetRangeUser(35000, 68000);
            double xp = py->GetBinCenter(py->GetMaximumBin());
            py->GetXaxis()->SetRangeUser(68000, 110000);
            double xd = py->GetBinCenter(py->GetMaximumBin());
            std::cout << std::setw(8) << xp << " " << std::setw(8) << xd << "  | ";
            delete py;
        }
        std::cout << '\n';
    }
}
