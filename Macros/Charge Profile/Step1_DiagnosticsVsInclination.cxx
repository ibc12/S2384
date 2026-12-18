// =============================================================================
// Step1_DiagnosticsVsInclination.cxx
// -----------------------------------------------------------------------------
// Characterises the L1 charge information as a function of the inclination of
// the light track with respect to the pad plane, eps = asin|u_z|
// (eps = 0 <-> phi = +-90 deg, track parallel to the pad plane).
//
//  1) phi <-> eps relation
//  2) "Sawtooth" (roughness) of the ActRoot charge profile vs eps
//  3) Fraction of saturated pads vs eps
//  4) Charge linearity: Qtotal / E_visible(SRIM) vs eps, for protons and deuterons,
//     compared with the GET ballistic-deficit model
//  5) RawTL/TL vs eps (RawTL mixes pad and time-bucket units)
//  6) L1 PID (RawTL vs Qtotal) in eps classes, with the p and d cuts
//  7) Example profiles for different eps
// Input : ./Outputs/L1_skim_7Li_F.root (CP::kSkimFile) (Step0)
// Output: ./Outputs/step1_*.png, ./Outputs/step1.root
// =============================================================================
#include "ActCutsManager.h"
#include "ActMergerData.h"

#include "TCanvas.h"
#include "TFile.h"
#include "TGraph.h"
#include "TH2D.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TProfile.h"
#include "TStyle.h"
#include "TTree.h"

#include <iostream>

#include "../../PrettyStyle.C"
#include "ChargeProfileUtils.h"

void Step1_DiagnosticsVsInclination()
{
    PrettyStyle(false, true);
    gStyle->SetPadRightMargin(0.13);

    TFile fin(CP::kSkimFile);
    auto* t = (TTree*)fin.Get("L1");
    ActRoot::MergerData* m = nullptr;
    std::vector<float>*vx = 0, *vy = 0, *vz = 0, *vq = 0, *lp = 0, *ld = 0;
    std::vector<bool>* vs = 0;
    bool inP, inD;
    t->SetBranchAddress("MergerData", &m);
    t->SetBranchAddress("vx", &vx);
    t->SetBranchAddress("vy", &vy);
    t->SetBranchAddress("vz", &vz);
    t->SetBranchAddress("vq", &vq);
    t->SetBranchAddress("vsat", &vs);
    t->SetBranchAddress("linePoint", &lp);
    t->SetBranchAddress("lineDir", &ld);
    t->SetBranchAddress("inP", &inP);
    t->SetBranchAddress("inD", &inD);

    ActPhysics::SRIM srim;
    srim.ReadTable("p", CP::kSRIMDir + "1H_900mb_CF4_95-5.txt");
    srim.ReadTable("d", CP::kSRIMDir + "2H_900mb_CF4_95-5.txt");
    CP::GETResponse get;

    ActRoot::CutsManager<std::string> cuts;
    cuts.ReadCut("p", "../../PostAnalysis/Cuts/pid_p_l1_7Li.root");
    cuts.ReadCut("d", "../../PostAnalysis/Cuts/pid_d_l1_7Li.root");

    auto* hPhiEps = new TH2D("hPhiEps", "L1 p+d;#phi_{Light} [#circ];#varepsilon [#circ]", 180, -180, 180, 90, 0, 90);
    auto* pRoughP = new TProfile("pRoughP", ";#varepsilon [#circ];Roughness", 18, 0, 90, "s");
    auto* hRoughP = new TH2D("hRoughP", "Protons (L1 p cut);#varepsilon [#circ];Roughness of ActRoot profile", 45, 0, 90,
                             60, 0, 15);
    auto* pSatP = new TProfile("pSatP", ";#varepsilon [#circ];Fraction of saturated pads", 18, 0, 90);
    auto* pSatD = new TProfile("pSatD", ";#varepsilon [#circ];Fraction of saturated pads", 18, 0, 90);
    auto* pQEP = new TProfile("pQEP", ";#varepsilon [#circ];Q_{total}/E_{vis}", 18, 0, 90);
    auto* pQED = new TProfile("pQED", ";#varepsilon [#circ];Q_{total}/E_{vis}", 18, 0, 90);
    auto* pQEPnoSat = new TProfile("pQEPnoSat", ";#varepsilon [#circ];Q_{total}/E_{vis}", 18, 0, 90);
    auto* pQEDnoSat = new TProfile("pQEDnoSat", ";#varepsilon [#circ];Q_{total}/E_{vis}", 18, 0, 90);
    auto* pDefModel = new TProfile("pDefModel", ";#varepsilon [#circ];GET deficit", 18, 0, 90);
    auto* hQEP = new TH2D("hQEP", "Protons;#varepsilon [#circ];Q_{total}/E_{vis} [au/MeV]", 45, 0, 90, 120, 0, 120000);
    auto* hQED = new TH2D("hQED", "Deuterons;#varepsilon [#circ];Q_{total}/E_{vis} [au/MeV]", 45, 0, 90, 120, 0, 120000);
    auto* hAllQE = new TH2D("hAllQE", "All L1 (no PID cut);#varepsilon [#circ];Q_{total}/E_{vis,p}(TL) [au/MeV]", 15, 0, 75,
                            240, 0, 120000);
    auto* hRawRatio = new TH2D("hRawRatio", ";#varepsilon [#circ];RawTL / TL [mm^{-1}]", 45, 0, 90, 100, 0.3, 0.55);
    std::vector<double> epsEdges {0, 30, 50, 65, 90};
    std::vector<TH2D*> hPID;
    for(size_t k = 0; k + 1 < epsEdges.size(); k++)
        hPID.push_back(new TH2D(TString::Format("hPID%zu", k),
                                TString::Format("%.0f#circ < #varepsilon < %.0f#circ;Raw TL [au];Q_{total} [au]",
                                                epsEdges[k], epsEdges[k + 1]),
                                200, 0, 120, 200, 0, 3e5));
    auto* hPIDall = new TH2D("hPIDall", "All L1;Raw TL [au];Q_{total} [au]", 200, 0, 120, 200, 0, 3e5);

    // examples
    std::vector<double> exEps {5, 20, 35, 50, 65, 80};
    std::vector<TH1D*> exH(exEps.size(), nullptr);
    std::vector<TString> exT(exEps.size());

    for(Long64_t i = 0; i < t->GetEntries(); i++)
    {
        t->GetEntry(i);
        if(vx->size() < 5)
            continue;
        auto tr = CP::BuildTrack(*m, *vx, *vy, *vz, *vq, *vs, *lp, *ld);
        hPhiEps->Fill(m->fPhiLight, tr.eps);
        hPIDall->Fill(m->fLight.fRawTL, m->fLight.fQtotal);
        for(size_t k = 0; k < hPID.size(); k++)
            if(tr.eps >= epsEdges[k] && tr.eps < epsEdges[k + 1])
                hPID[k]->Fill(m->fLight.fRawTL, m->fLight.fQtotal);
        hRawRatio->Fill(tr.eps, m->fLight.fRawTL / m->fLight.fTL);
        // saturation
        int nsat = 0;
        for(bool b : tr.sat)
            nsat += b;
        double fsat = double(nsat) / tr.sat.size();
        // visible energy: from the first voxel to the end, using TL as range
        double sFirst = 1e9;
        for(auto& p : tr.pos)
            sFirst = std::min(sFirst, (p - tr.rpOnLine).Dot(tr.u));
        sFirst = std::max(0., sFirst);
        double L = std::min(CP::PadChord(tr.u), 60.);
        double def = get.Deficit(L * std::abs(tr.u.Z()) / CP::kVDrift);
        // quality window: tracks fully contained, not too short
        bool okTL = m->fLight.fTL > 30 && m->fLight.fTL < 200;
        if(okTL)
        {
            double Ep = srim.EvalEnergy("p", std::max(0., m->fLight.fTL - sFirst));
            if(Ep > 0.5)
                hAllQE->Fill(tr.eps, m->fLight.fQtotal / Ep);
        }
        if(inP)
        {
            auto h = CP::ActRootProfile(tr);
            double r = CP::Roughness(h);
            pRoughP->Fill(tr.eps, r);
            hRoughP->Fill(tr.eps, r);
            pSatP->Fill(tr.eps, fsat);
            if(okTL)
            {
                double Evis = srim.EvalEnergy("p", std::max(0., m->fLight.fTL - sFirst));
                if(Evis > 0.5)
                {
                    pQEP->Fill(tr.eps, m->fLight.fQtotal / Evis);
                    hQEP->Fill(tr.eps, m->fLight.fQtotal / Evis);
                    if(nsat == 0)
                        pQEPnoSat->Fill(tr.eps, m->fLight.fQtotal / Evis);
                    pDefModel->Fill(tr.eps, def);
                }
            }
            for(size_t k = 0; k < exEps.size(); k++)
                if(!exH[k] && std::abs(tr.eps - exEps[k]) < 2 && m->fLight.fTL > 80 && m->fLight.fTL < 140)
                {
                    exH[k] = new TH1D(h);
                    exH[k]->SetName(TString::Format("hEx%zu", k));
                    exT[k] = TString::Format("#varepsilon = %.1f#circ, #phi = %.0f#circ, TL = %.0f mm", tr.eps,
                                             m->fPhiLight, m->fLight.fTL);
                }
        }
        if(inD)
        {
            pSatD->Fill(tr.eps, fsat);
            if(okTL)
            {
                double Evis = srim.EvalEnergy("d", std::max(0., m->fLight.fTL - sFirst));
                if(Evis > 0.5)
                {
                    pQED->Fill(tr.eps, m->fLight.fQtotal / Evis);
                    hQED->Fill(tr.eps, m->fLight.fQtotal / Evis);
                    if(nsat == 0)
                        pQEDnoSat->Fill(tr.eps, m->fLight.fQtotal / Evis);
                }
            }
        }
    }

    // ----------------------------------------------------------- drawing
    auto* c1 = new TCanvas("c1", "phi-eps", 1400, 600);
    c1->Divide(2, 1);
    c1->cd(1);
    hPhiEps->Draw("colz");
    c1->cd(2);
    hRawRatio->Draw("colz");
    auto* fRaw = new TF1("fRaw", "sqrt(pow(cos(x*TMath::DegToRad())/2.,2)+pow(sin(x*TMath::DegToRad())/2.84032,2))", 0, 90);
    fRaw->SetLineColor(kRed);
    fRaw->Draw("same");
    c1->SaveAs("./Outputs/step1_phi_eps_rawTL.png");

    auto* c2 = new TCanvas("c2", "roughness", 1400, 600);
    c2->Divide(2, 1);
    c2->cd(1);
    hRoughP->Draw("colz");
    auto* pR = new TProfile(*pRoughP);
    pR->SetErrorOption("");
    pR->SetMarkerStyle(20);
    pR->SetMarkerColor(kRed);
    pR->SetLineColor(kRed);
    pR->Draw("same");
    c2->cd(2);
    pSatP->SetMarkerStyle(20);
    pSatP->SetLineColor(kBlue + 1);
    pSatP->SetMarkerColor(kBlue + 1);
    pSatD->SetMarkerStyle(21);
    pSatD->SetLineColor(kRed + 1);
    pSatD->SetMarkerColor(kRed + 1);
    pSatD->SetMinimum(0);
    pSatD->SetMaximum(std::max(pSatD->GetMaximum(), pSatP->GetMaximum()) * 1.2);
    pSatD->Draw();
    pSatP->Draw("same");
    auto* l2 = new TLegend(0.2, 0.7, 0.5, 0.88);
    l2->AddEntry(pSatP, "p cut", "lp");
    l2->AddEntry(pSatD, "d cut", "lp");
    l2->Draw();
    c2->SaveAs("./Outputs/step1_roughness_saturation.png");

    // normalise Q/E to eps < 20
    auto norm = [](TProfile* p)
    {
        double s = 0, w = 0;
        for(int b = 1; b <= p->GetNbinsX(); b++)
            if(p->GetBinCenter(b) < 20 && p->GetBinEntries(b) > 0)
            {
                s += p->GetBinContent(b) * p->GetBinEntries(b);
                w += p->GetBinEntries(b);
            }
        auto* h = p->ProjectionX(TString(p->GetName()) + "_n");
        if(w > 0)
            h->Scale(w / s);
        return h;
    };
    auto* c3 = new TCanvas("c3", "Q/E", 1500, 600);
    c3->Divide(3, 1);
    c3->cd(1);
    hQEP->Draw("colz");
    c3->cd(2);
    hQED->Draw("colz");
    c3->cd(3);
    auto* nP = norm(pQEP);
    auto* nD = norm(pQED);
    auto* nPs = norm(pQEPnoSat);
    auto* nDs = norm(pQEDnoSat);
    nP->SetTitle(";#varepsilon [#circ];(Q_{total}/E_{vis}) / (Q_{total}/E_{vis})_{#varepsilon<20#circ}");
    nP->SetMinimum(0.4);
    nP->SetMaximum(1.3);
    nP->SetMarkerStyle(20);
    nP->SetMarkerColor(kBlue + 1);
    nP->SetLineColor(kBlue + 1);
    nD->SetMarkerStyle(21);
    nD->SetMarkerColor(kRed + 1);
    nD->SetLineColor(kRed + 1);
    nPs->SetMarkerStyle(24);
    nPs->SetMarkerColor(kBlue + 1);
    nPs->SetLineColor(kBlue + 1);
    nDs->SetMarkerStyle(25);
    nDs->SetMarkerColor(kRed + 1);
    nDs->SetLineColor(kRed + 1);
    auto* hDef = pDefModel->ProjectionX("hDef");
    hDef->SetLineColor(kBlack);
    hDef->SetLineWidth(3);
    hDef->SetLineStyle(2);
    nP->Draw("p");
    nD->Draw("p same");
    nPs->Draw("p same");
    nDs->Draw("p same");
    hDef->Draw("hist l same");
    auto* l3 = new TLegend(0.18, 0.18, 0.6, 0.42);
    l3->AddEntry(nP, "p cut", "p");
    l3->AddEntry(nPs, "p cut, no saturated pad", "p");
    l3->AddEntry(nD, "d cut", "p");
    l3->AddEntry(nDs, "d cut, no saturated pad", "p");
    l3->AddEntry(hDef, "GET ballistic deficit model", "l");
    l3->Draw();
    c3->SaveAs("./Outputs/step1_QoverE.png");

    auto* c4 = new TCanvas("c4", "PID", 1500, 1000);
    c4->Divide(3, 2);
    c4->cd(1);
    gPad->SetLogz();
    hPIDall->Draw("colz");
    cuts.DrawCut("p");
    cuts.DrawCut("d");
    for(size_t k = 0; k < hPID.size(); k++)
    {
        c4->cd(k + 2);
        gPad->SetLogz();
        hPID[k]->Draw("colz");
        cuts.DrawCut("p");
        cuts.DrawCut("d");
    }
    c4->SaveAs("./Outputs/step1_PID_vs_eps.png");

    auto* c5 = new TCanvas("c5", "examples", 1500, 900);
    c5->Divide(3, 2);
    for(size_t k = 0; k < exH.size(); k++)
    {
        c5->cd(k + 1);
        if(!exH[k])
            continue;
        exH[k]->SetTitle(exT[k] + ";s [mm];Q [au]");
        exH[k]->SetLineColor(kAzure + 2);
        exH[k]->GetXaxis()->SetRangeUser(-5, 160);
        exH[k]->Draw("hist");
        auto* lab = new TLatex();
        lab->SetNDC();
        lab->SetTextSize(0.045);
        lab->DrawLatex(0.15, 0.85, exT[k]);
    }
    c5->SaveAs("./Outputs/step1_example_profiles.png");

    // print summary table
    std::cout << "\n eps bin | roughness(p) | fsat(p) | fsat(d) | Q/E p (norm) | Q/E d (norm) | GET deficit\n";
    for(int b = 1; b <= 18; b++)
        std::cout << std::setw(5) << pRoughP->GetBinLowEdge(b) << "-" << pRoughP->GetBinLowEdge(b) + 5 << " | "
                  << std::setw(10) << pRoughP->GetBinContent(b) << " | " << std::setw(7) << pSatP->GetBinContent(b)
                  << " | " << std::setw(7) << pSatD->GetBinContent(b) << " | " << std::setw(8) << nP->GetBinContent(b)
                  << " | " << std::setw(8) << nD->GetBinContent(b) << " | " << hDef->GetBinContent(b) << "  (Np="
                  << pRoughP->GetBinEntries(b) << ")\n";

    TFile fout("./Outputs/step1.root", "recreate");
    for(TObject* o : std::vector<TObject*> {hPhiEps, pRoughP, hRoughP, pSatP, pSatD, pQEP, pQED, pQEPnoSat, pQEDnoSat,
                                            pDefModel, hQEP, hQED, hRawRatio, hPIDall, hAllQE})
        o->Write();
    for(auto* h : hPID)
        h->Write();
}
