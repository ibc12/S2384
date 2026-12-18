// =============================================================================
// Step8_LightPID_TMVA.cxx
// -----------------------------------------------------------------------------
// Supervised light-only PID (ROOT TMVA), 2-fold cross validation.
//   Signal     : clean protons      inP && -1.5 < Ex(8Li) < 4.0 MeV
//   Background : elastic deuterons  |Ex(7Li, d hyp.)| < 0.6 MeV and
//                 - "notP": outside the p cut (d cut + between / outside both cuts:
//                           closer to the low-charge deuterons that leak), or
//                 - "dcut": inside the d cut (needed when the Step2 pad-column fit
//                           variables are used: they only exist for inP || inD)
//   Folds      : fold = (run + entry) % 2. A model trained on fold k scores the events
//                of fold 1-k -> every event (incl. the ones used for training) gets an
//                out-of-fold score. Inside each fold TMVA keeps 25% as its own test
//                sample (KS overtraining check printed in the TMVA output file).
//   Weights    : signal and background are separately flattened in eps (5 deg bins,
//                weight capped at 10x the median) so that the few protons at large
//                eps are not ignored. eps is an input of every method.
//   Inputs     : NO (TL, theta)-only functions. Charge-scale features are the
//                eps-normalised z of Step8_LightPID_Calibrate.
// Variants (method names):
//   BDT_Q   : charge scale only   eps, z_lQE, z_lQcE, z_lgP, z_lgPmean, z_lgPfar, z_lgPnear  [B = notP]
//   FIS_Q   : Fisher on the same inputs                                                      [B = notP]
//   BDT_QS  : charge + shape/voxel: + slopeP, lBragg, fSat, fQSat, lqMax, width, wRMS        [B = notP]
//   BDT_QSPC: BDT_QS + Step2 pad-column fit (lChi2R, sigPC)                                  [B = dcut]
//   BDT_S   : shape only (no charge scale): eps, slopeP, lBragg, fSat, fQSat, lqMax, width,
//             wRMS, lChi2R, sigPC                                                            [B = dcut]
// Output: ./Outputs/step8_scores.root (friend tree "Scores", same order as "Feat")
//         ./Outputs/step8_tmva_<variant>_fold<k>.root and dataset folders
//           ./Outputs/step8_tmva_ds/ (weights)
// Usage : root -l -b -q 'Step8_LightPID_TMVA.cxx+O'
// =============================================================================
#include "TFile.h"
#include "TMVA/DataLoader.h"
#include "TMVA/Factory.h"
#include "TMVA/Reader.h"
#include "TMVA/Tools.h"
#include "TSystem.h"
#include "TTree.h"

#include <iostream>
#include <map>
#include <memory>

#include "Step8_LightPID_Common.h"

namespace
{
struct Variant
{
    std::string name;
    std::string method; // "BDT" or "Fisher"
    std::vector<std::string> vars;
    bool bkgDcut; // true: B = d cut; false: B = outside p cut
};
} // namespace

void Step8_LightPID_TMVA()
{
    TMVA::Tools::Instance();
    // ---------------------------------------------------------------- inputs
    TFile ff("./Outputs/step8_features.root");
    auto* tf = (TTree*)ff.Get("Feat");
    TFile fc("./Outputs/step8_calib.root");
    auto* tz = (TTree*)fc.Get("Z");
    tf->AddFriend(tz);
    const std::vector<std::string> allVars {"eps",    "z_lQE",  "z_lQcE", "z_lgP", "z_lgPmean", "z_lgPfar",
                                            "z_lgPnear", "slopeP", "lBragg", "fSat",  "fQSat",     "lqMax",
                                            "width",  "wRMS",   "lChi2R", "sigPC"};
    std::map<std::string, double> v;
    for(auto& n : allVars)
        tf->SetBranchAddress(n.c_str(), &v[n]);
    int run, entry;
    bool inP, inD, hasPC;
    double exTL, exDD;
    tf->SetBranchAddress("run", &run);
    tf->SetBranchAddress("entry", &entry);
    tf->SetBranchAddress("inP", &inP);
    tf->SetBranchAddress("inD", &inD);
    tf->SetBranchAddress("hasPC", &hasPC);
    tf->SetBranchAddress("exTL", &exTL);
    tf->SetBranchAddress("exDD", &exDD);

    const std::vector<std::string> vQ {"eps", "z_lQE", "z_lQcE", "z_lgP", "z_lgPmean", "z_lgPfar", "z_lgPnear"};
    std::vector<std::string> vQS = vQ;
    for(auto s : {"slopeP", "lBragg", "fSat", "fQSat", "lqMax", "width", "wRMS"})
        vQS.push_back(s);
    std::vector<std::string> vQSPC = vQS;
    vQSPC.push_back("lChi2R");
    vQSPC.push_back("sigPC");
    const std::vector<std::string> vS {"eps",   "slopeP", "lBragg", "fSat",   "fQSat",
                                       "lqMax", "width",  "wRMS",   "lChi2R", "sigPC"};
    std::vector<Variant> variants {{"BDT_Q", "BDT", vQ, false},
                                   {"FIS_Q", "Fisher", vQ, false},
                                   {"BDT_QS", "BDT", vQS, false},
                                   {"BDT_QSPC", "BDT", vQSPC, true},
                                   {"BDT_S", "BDT", vS, true}};

    // ---------------------------------------------------------------- eps flattening weights
    const int nB = 15;
    std::vector<double> nS(nB, 0), nBn(nB, 0), nBd(nB, 0);
    std::vector<int> cls(tf->GetEntries(), 0); // 1 = S, 2 = B notP, 4 = B dcut (bit mask)
    for(Long64_t i = 0; i < tf->GetEntries(); i++)
    {
        tf->GetEntry(i);
        int b = std::clamp(int(v["eps"] / 5), 0, nB - 1);
        int c = 0;
        if(S8::IsTrainP(inP, exTL) && hasPC)
        {
            c |= 1;
            nS[b]++;
        }
        if(S8::IsDnotP(inP, exDD))
        {
            c |= 2;
            nBn[b]++;
        }
        if(S8::IsDcut(inD, exDD) && hasPC)
        {
            c |= 4;
            nBd[b]++;
        }
        cls[i] = c;
    }
    auto weights = [&](const std::vector<double>& n)
    {
        std::vector<double> w(nB, 0), nz;
        for(int b = 0; b < nB; b++)
            if(n[b] > 0)
            {
                w[b] = 1. / n[b];
                nz.push_back(w[b]);
            }
        double cap = 10 * S8::MedianOf(nz);
        double sumN = 0, sumW = 0;
        for(int b = 0; b < nB; b++)
        {
            w[b] = std::min(w[b], cap);
            sumN += n[b];
            sumW += n[b] * w[b];
        }
        for(auto& x : w)
            x *= sumN / sumW; // mean weight 1
        return w;
    };
    auto wS = weights(nS), wBn = weights(nBn), wBd = weights(nBd);

    // ---------------------------------------------------------------- training
    gSystem->mkdir("./Outputs/step8_tmva_ds", true);
    std::map<std::string, std::vector<double>> scores; // per variant, per event
    for(auto& var : variants)
        scores[var.name].assign(tf->GetEntries(), -99);

    for(auto& var : variants)
    {
        for(int fold = 0; fold < 2; fold++)
        {
            TString outName = TString::Format("./Outputs/step8_tmva_%s_fold%d.root", var.name.c_str(), fold);
            auto fout = std::unique_ptr<TFile>(TFile::Open(outName, "recreate"));
            TMVA::Factory factory(TString::Format("S8_%s_f%d", var.name.c_str(), fold), fout.get(),
                                  "!V:Silent:!Color:!DrawProgressBar:AnalysisType=Classification");
            // dataset dir = weights folder (kept inside Outputs)
            TMVA::DataLoader loader("./Outputs/step8_tmva_ds");
            for(auto& n : var.vars)
                loader.AddVariable(n.c_str(), 'D');
            std::vector<double> ev(var.vars.size());
            int nTrS = 0, nTrB = 0;
            for(Long64_t i = 0; i < tf->GetEntries(); i++)
            {
                int c = cls[i];
                bool isS = c & 1, isB = var.bkgDcut ? (c & 4) : (c & 2);
                if(!isS && !isB)
                    continue;
                tf->GetEntry(i);
                if(((run + entry) % 2) != fold)
                    continue;
                for(size_t k = 0; k < var.vars.size(); k++)
                    ev[k] = v[var.vars[k]];
                int b = std::clamp(int(v["eps"] / 5), 0, nB - 1);
                // TMVA test sample: 1 out of 4 events (deterministic)
                bool test = (entry / 2) % 4 == 0;
                if(isS)
                {
                    if(test)
                        loader.AddSignalTestEvent(ev, wS[b]);
                    else
                        loader.AddSignalTrainingEvent(ev, wS[b]);
                    nTrS++;
                }
                else
                {
                    double w = var.bkgDcut ? wBd[b] : wBn[b];
                    if(test)
                        loader.AddBackgroundTestEvent(ev, w);
                    else
                        loader.AddBackgroundTrainingEvent(ev, w);
                    nTrB++;
                }
            }
            std::cout << var.name << " fold " << fold << ": S = " << nTrS << ", B = " << nTrB << '\n';
            loader.PrepareTrainingAndTestTree("", "NormMode=EqualNumEvents:!V");
            if(var.method == "BDT")
                factory.BookMethod(&loader, TMVA::Types::kBDT, var.name.c_str(),
                                   // strongly regularised: only ~600 weighted protons per training fold
                                   // (NTrees=400, depth 3, 5% nodes overtrained on the signal: KS(S) ~ 0.01)
                                   "!H:!V:NTrees=200:MinNodeSize=10%:MaxDepth=2:BoostType=Grad:Shrinkage=0.05:"
                                   "UseBaggedBoost:BaggedSampleFraction=0.5:nCuts=30");
            else
                factory.BookMethod(&loader, TMVA::Types::kFisher, var.name.c_str(), "!H:!V");
            factory.TrainAllMethods();
            factory.TestAllMethods();
            factory.EvaluateAllMethods();
            std::cout << "  ROC integral (TMVA test sample): " << factory.GetROCIntegral(&loader, var.name.c_str())
                      << '\n';
            fout->Close();

            // apply to the OTHER fold
            TMVA::Reader reader("!Color:Silent");
            std::vector<float> rv(var.vars.size());
            for(size_t k = 0; k < var.vars.size(); k++)
                reader.AddVariable(var.vars[k].c_str(), &rv[k]);
            TString wfile = TString::Format("./Outputs/step8_tmva_ds/weights/S8_%s_f%d_%s.weights.xml", var.name.c_str(),
                                            fold, var.name.c_str());
            reader.BookMVA(var.name.c_str(), wfile);
            for(Long64_t i = 0; i < tf->GetEntries(); i++)
            {
                tf->GetEntry(i);
                if(((run + entry) % 2) == fold)
                    continue;
                for(size_t k = 0; k < var.vars.size(); k++)
                    rv[k] = v[var.vars[k]];
                scores[var.name][i] = reader.EvaluateMVA(var.name.c_str());
            }
        }
    }

    // ---------------------------------------------------------------- friend tree
    TFile fs("./Outputs/step8_scores.root", "recreate");
    auto* ts = new TTree("Scores", "out-of-fold TMVA scores (friend of Feat)");
    std::map<std::string, double> sv;
    for(auto& var : variants)
        ts->Branch(var.name.c_str(), &sv[var.name]);
    for(Long64_t i = 0; i < tf->GetEntries(); i++)
    {
        for(auto& var : variants)
            sv[var.name] = scores[var.name][i];
        ts->Fill();
    }
    ts->Write();
    fs.Close();
    std::cout << "Saved ./Outputs/step8_scores.root\n";
}
