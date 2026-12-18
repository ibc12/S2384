// =============================================================================
// Step8_LightPID_Calibrate.cxx
// -----------------------------------------------------------------------------
// eps calibration of the charge-scale PID features of Step8_LightPID_Features:
//   for each feature f in {lQE, lQcE, lgP, lgPmean, lgPfar, lgPnear}
//     muP(eps): pol2 fit of the median of the clean-proton sample
//               (p cut, -1.5 < Ex(8Li) < 4.0 MeV) in 5 deg eps bins
//     muD(eps): pol2 fit of the median of the elastic-d sample
//               (d cut, |Ex(7Li, d hyp.)| < 0.6 MeV)
//   and the normalised variable z_f = (f - muP) / (muD - muP)  (~0 p, ~1 d).
// Simple combinations kept as extra cut-based discriminants:
//   zMax = max(z_lgP, z_lQcE)  (leaked d have a LOW Qtotal - that is why they are in
//                               the p cut - but a normal per-column gain)
//   zAvg = (z_lgP + z_lQcE) / 2
// Outputs: ./Outputs/step8_calib.root  (TF1 muP_f, muD_f + friend tree "Z")
//          ./Outputs/step8_calib_vsEps.png, ./Outputs/step8_z_distributions.png
// Usage  : root -l -b -q 'Step8_LightPID_Calibrate.cxx+O'
// =============================================================================
#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TTree.h"

#include <iostream>

#include "Step8_LightPID_Common.h"

void Step8_LightPID_Calibrate()
{
    gStyle->SetOptStat(0);
    TFile fin("./Outputs/step8_features.root");
    auto* t = (TTree*)fin.Get("Feat");
    const std::vector<std::string> feats {"lQE", "lQcE", "lgP", "lgPmean", "lgPfar", "lgPnear"};
    std::map<std::string, double> val;
    for(auto& f : feats)
        t->SetBranchAddress(f.c_str(), &val[f]);
    bool inP, inD;
    double eps, exTL, exDD;
    t->SetBranchAddress("inP", &inP);
    t->SetBranchAddress("inD", &inD);
    t->SetBranchAddress("eps", &eps);
    t->SetBranchAddress("exTL", &exTL);
    t->SetBranchAddress("exDD", &exDD);

    // ---- medians in 5 deg bins
    const int nB = 15;
    std::map<std::string, std::vector<std::vector<double>>> vp, vd;
    for(auto& f : feats)
    {
        vp[f].resize(nB);
        vd[f].resize(nB);
    }
    for(Long64_t i = 0; i < t->GetEntries(); i++)
    {
        t->GetEntry(i);
        int b = int(eps / 5);
        if(b < 0 || b >= nB)
            continue;
        bool p = S8::IsTrainP(inP, exTL), d = S8::IsDcut(inD, exDD);
        for(auto& f : feats)
        {
            if(val[f] < 0)
                continue; // undefined feature (-10)
            if(p)
                vp[f][b].push_back(val[f]);
            if(d)
                vd[f][b].push_back(val[f]);
        }
    }
    TFile fout("./Outputs/step8_calib.root", "recreate");
    S8::Calib cal;
    std::map<std::string, TGraphErrors*> gp, gd;
    for(auto& f : feats)
    {
        gp[f] = new TGraphErrors();
        gd[f] = new TGraphErrors();
        for(int b = 0; b < nB; b++)
        {
            double e = 5 * b + 2.5;
            auto add = [&](TGraphErrors* g, std::vector<double>& v)
            {
                if(v.size() < 8)
                    return;
                double med = S8::MedianOf(v);
                // robust error: 1.25 * MAD-like spread / sqrt(n)
                std::vector<double> dev;
                for(auto x : v)
                    dev.push_back(std::abs(x - med));
                double sig = 1.4826 * S8::MedianOf(dev);
                int n = g->GetN();
                g->SetPoint(n, e, med);
                g->SetPointError(n, 0, 1.25 * sig / std::sqrt(v.size()));
            };
            add(gp[f], vp[f][b]);
            add(gd[f], vd[f][b]);
        }
        cal.muP[f] = new TF1(("muP_" + f).c_str(), "pol2", 0, 75);
        cal.muD[f] = new TF1(("muD_" + f).c_str(), "pol2", 0, 75);
        gp[f]->Fit(cal.muP[f], "QR0");
        gd[f]->Fit(cal.muD[f], "QR0");
        fout.cd();
        cal.muP[f]->Write();
        cal.muD[f]->Write();
        gp[f]->Write(("gP_" + f).c_str());
        gd[f]->Write(("gD_" + f).c_str());
        std::cout << f << ": muD-muP at eps = 10, 45, 55, 67 deg: ";
        for(double e : {10., 45., 55., 67.})
            std::cout << cal.muD[f]->Eval(e) - cal.muP[f]->Eval(e) << "  ";
        std::cout << '\n';
    }

    // ---- friend tree with z variables
    auto* tz = new TTree("Z", "eps-normalised charge PID variables (friend of Feat)");
    std::map<std::string, double> z;
    for(auto& f : feats)
        tz->Branch(("z_" + f).c_str(), &z[f]);
    double zMax, zAvg;
    tz->Branch("zMax", &zMax);
    tz->Branch("zAvg", &zAvg);
    for(Long64_t i = 0; i < t->GetEntries(); i++)
    {
        t->GetEntry(i);
        for(auto& f : feats)
            z[f] = val[f] > 0 ? cal.Z(f, val[f], eps) : -5;
        zMax = std::max(z["lgP"], z["lQcE"]);
        zAvg = 0.5 * (z["lgP"] + z["lQcE"]);
        tz->Fill();
    }
    fout.cd();
    tz->Write();

    // ---- figures
    t->AddFriend(tz);
    auto* c1 = new TCanvas("c1", "calib", 1500, 900);
    c1->Divide(3, 2);
    int ip = 1;
    for(auto& f : feats)
    {
        c1->cd(ip++);
        auto* h = new TH2D(("h2_" + f).c_str(), (f + " vs #varepsilon (all L1);#varepsilon [#circ];" + f).c_str(), 75, 0, 75,
                           150, 10.5, 11.8);
        t->Draw((f + ":eps>>h2_" + f).c_str(), "", "goff");
        h->Draw("colz");
        gPad->SetLogz();
        gp[f]->SetMarkerStyle(20);
        gp[f]->SetMarkerColor(kRed);
        gd[f]->SetMarkerStyle(21);
        gd[f]->SetMarkerColor(kMagenta + 2);
        gp[f]->Draw("p same");
        gd[f]->Draw("p same");
        cal.muP[f]->SetLineColor(kRed);
        cal.muD[f]->SetLineColor(kMagenta + 2);
        cal.muP[f]->Draw("same");
        cal.muD[f]->Draw("same");
    }
    c1->SaveAs("./Outputs/step8_calib_vsEps.png");

    // z distributions per eps class: clean p, elastic d (d cut), p-cut events in the 5.75 window
    auto* c2 = new TCanvas("c2", "z", 1800, 900);
    c2->Divide(5, 2);
    for(int k = 0; k < S8::NClasses(); k++)
    {
        TString ce = TString::Format("eps>=%g && eps<%g", S8::kEpsEdges[k], S8::kEpsEdges[k + 1]);
        for(int iv = 0; iv < 2; iv++)
        {
            TString var = iv == 0 ? "z_lQE" : "z_lgP";
            c2->cd(k + 1 + 5 * iv);
            TString sel[3] {"inP && exTL>-1.5 && exTL<4.0", "inD && abs(exDD)<0.6", "inP && abs(exTL-5.75)<0.35"};
            int col[3] {kRed + 1, kMagenta + 2, kBlack};
            auto* leg = new TLegend(0.5, 0.65, 0.9, 0.9);
            for(int s = 0; s < 3; s++)
            {
                auto* h = new TH1D(TString::Format("hz%d%d%d", k, iv, s),
                                   TString::Format("%g#circ#leq#varepsilon<%g#circ;%s;norm.", S8::kEpsEdges[k],
                                                   S8::kEpsEdges[k + 1], var.Data()),
                                   60, -1, 2);
                t->Draw(var + ">>" + h->GetName(), sel[s] + " && " + ce, "goff");
                if(h->Integral() > 0)
                    h->Scale(1. / h->Integral());
                h->SetLineColor(col[s]);
                h->SetLineWidth(2);
                h->SetMaximum(0.25);
                h->Draw(s == 0 ? "hist" : "hist same");
                leg->AddEntry(h, s == 0 ? "clean p" : (s == 1 ? "elastic d (d cut)" : "p cut, Ex~5.75"), "l");
            }
            leg->Draw();
        }
    }
    c2->SaveAs("./Outputs/step8_z_distributions.png");
    fout.Close();
}
