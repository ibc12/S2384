// =============================================================================
// Step2_FitProfiles.cxx
// -----------------------------------------------------------------------------
// For every L1 event inside the PostAnalysis proton cut (pid_p_l1_7Li) and, for
// reference, every event inside the deuteron cut:
//   1) Build the charge profile along the track
//        (a) ActRoot method (exact replica of MergerDetector::ComputeQProfile)
//        (b) "pad-column" method (alternative, see Step4 and report)
//        (c) ActRoot method but with the fine z of each voxel (Voxel::fZs, 0.71 mm)
//   2) Fit the theoretical SRIM curve:  A * [S(E(r)) (x) Gauss(sigma)](R - s)
//      free parameters: amplitude A, range R (end point of the SRIM curve) and the
//      smearing sigma (diffusion + pad size + electronics). Fitted with the
//      proton AND the deuteron hypothesis (chi2 comparison = PID from the shape)
//   3) Range estimators stored:
//        TL     : ActRoot track length (RP -> last voxel)       [current method]
//        RBragg : ActRoot range from the profile (max/5 distal)
//        R      : end point of the fitted SRIM curve
//        RHalf  : distal position where the fitted curve = max/2 [requested]
//   4) Ex for each estimator (same reconstruction as Pipe2_Ex)
// Output: ./Outputs/step2_fits.root  (tree "Fits")
// =============================================================================
#include "ActMergerData.h"

#include "TFile.h"
#include "TTree.h"

#include <iostream>
#include <map>

#include "ChargeProfileUtils.h"

void Step2_FitProfiles(bool onlyP = false, bool allL1 = false)
{
    // allL1 = true: fit EVERY L1 event (needed by Step10, PID cuts vs eps) -> step2_fits_all.root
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

    // Ex from the official pipeline (to validate our Ex(TL))
    std::map<std::pair<int, int>, double> exPipe;
    {
        TFile fex(CP::kExPipeFile);
        auto* tex = (TTree*)fex.Get("Final_Tree");
        ActRoot::MergerData* mm = nullptr;
        double ex;
        tex->SetBranchAddress("MergerData", &mm);
        tex->SetBranchAddress("Ex", &ex);
        for(Long64_t i = 0; i < tex->GetEntries(); i++)
        {
            tex->GetEntry(i);
            if(!mm->fLight.IsFilled())
                exPipe[{mm->fRun, mm->fEntry}] = ex;
        }
    }

    CP::ExCalculator exc("7Li", "d", "p", "1H");
    ActPhysics::SRIM srimD;
    srimD.ReadTable("d", CP::kSRIMDir + "2H_900mb_CF4_95-5.txt");
    CP::BraggModel modelP(exc.GetSRIM(), "p");
    CP::BraggModel modelD(&srimD, "d");
    CP::GETResponse get;
    std::cout << "Bragg models built. Half-max offset (sigma=1.5 mm): p " << modelP.UHalf(1.5) << " mm, d "
              << modelD.UHalf(1.5) << " mm\n";

    TFile fout(allL1 ? "./Outputs/step2_fits_all.root" : "./Outputs/step2_fits.root", "recreate");
    auto* out = new TTree("Fits", "SRIM fits of L1 charge profiles");
    int run, entry, nVox, nSat;
    bool isP, isD;
    double eps, phi, theta, TL, rawTL, Qtot, rpx, rpz, uz, RBragg, sFirst, Qcorr;
    double exPipeline, exTL, exRBragg;
    // fit results: [0] ActRoot profile, [1] pad-column profile, [2] ActRoot profile with fine z
    const int nP = 3;
    double R[nP], sig[nP], RHalf[nP], RPeak[nP], chi2[nP], chi2D[nP], RD[nP], rough[nP], A[nP];
    bool ok[nP];
    double exR[nP], exRHalf[nP];
    out->Branch("run", &run);
    out->Branch("entry", &entry);
    out->Branch("inP", &isP);
    out->Branch("inD", &isD);
    out->Branch("nVox", &nVox);
    out->Branch("nSat", &nSat);
    out->Branch("eps", &eps);
    out->Branch("phi", &phi);
    out->Branch("theta", &theta);
    out->Branch("uz", &uz);
    out->Branch("TL", &TL);
    out->Branch("rawTL", &rawTL);
    out->Branch("Qtot", &Qtot);
    out->Branch("Qcorr", &Qcorr);
    out->Branch("rpx", &rpx);
    out->Branch("rpz", &rpz);
    out->Branch("sFirst", &sFirst);
    out->Branch("RBragg", &RBragg);
    out->Branch("exPipeline", &exPipeline);
    out->Branch("exTL", &exTL);
    out->Branch("exRBragg", &exRBragg);
    const char* tag[nP] {"AR", "PC", "ARF"};
    for(int k = 0; k < nP; k++)
    {
        out->Branch(TString::Format("ok_%s", tag[k]), &ok[k]);
        out->Branch(TString::Format("A_%s", tag[k]), &A[k]);
        out->Branch(TString::Format("R_%s", tag[k]), &R[k]);
        out->Branch(TString::Format("sig_%s", tag[k]), &sig[k]);
        out->Branch(TString::Format("RHalf_%s", tag[k]), &RHalf[k]);
        out->Branch(TString::Format("RPeak_%s", tag[k]), &RPeak[k]);
        out->Branch(TString::Format("chi2_%s", tag[k]), &chi2[k]);
        out->Branch(TString::Format("chi2D_%s", tag[k]), &chi2D[k]);
        out->Branch(TString::Format("RD_%s", tag[k]), &RD[k]);
        out->Branch(TString::Format("rough_%s", tag[k]), &rough[k]);
        out->Branch(TString::Format("exR_%s", tag[k]), &exR[k]);
        out->Branch(TString::Format("exRHalf_%s", tag[k]), &exRHalf[k]);
    }

    Long64_t nDone = 0;
    for(Long64_t i = 0; i < t->GetEntries(); i++)
    {
        t->GetEntry(i);
        if(!allL1 && !inP && (onlyP || !inD))
            continue;
        if(vx->size() < 5)
            continue;
        auto tr = CP::BuildTrack(*m, *vx, *vy, *vz, *vq, *vs, *lp, *ld);
        run = m->fRun;
        entry = m->fEntry;
        isP = inP;
        isD = inD;
        nVox = vx->size();
        nSat = 0;
        for(bool b : tr.sat)
            nSat += b;
        eps = tr.eps;
        uz = tr.u.Z();
        phi = m->fPhiLight;
        theta = m->fThetaLight;
        TL = m->fLight.fTL;
        rawTL = m->fLight.fRawTL;
        Qtot = m->fLight.fQtotal;
        rpx = m->fRP.X();
        rpz = m->fRP.Z();
        sFirst = 1e9;
        for(auto& p : tr.pos)
            sFirst = std::min(sFirst, (p - tr.rpOnLine).Dot(tr.u));
        auto it = exPipe.find({run, entry});
        exPipeline = (it != exPipe.end()) ? it->second : -999;

        auto hAR = CP::ActRootProfile(tr);
        auto hPC = CP::PadColumnProfile(tr, 1.0, nullptr);
        auto hPCc = CP::PadColumnProfile(tr, 1.0, &get, "hPCc");
        auto trF = CP::BuildTrack(*m, *vx, *vy, *vz, *vq, *vs, *lp, *ld, vzf);
        auto hARF = CP::ActRootProfile(trF, "hARF");
        Qcorr = hPCc.Integral() * 1.0; // charge per mm * 1 mm bins
        RBragg = CP::ActRootRangeFromProfile(hAR);
        exTL = exc.Ex(TL, theta, rpx);
        exRBragg = exc.Ex(RBragg, theta, rpx);
        TH1D* hs[nP] {&hAR, &hPC, &hARF};
        for(int k = 0; k < nP; k++)
        {
            auto fp = CP::FitProfile(*hs[k], modelP, TL);
            auto fd = CP::FitProfile(*hs[k], modelD, TL);
            ok[k] = fp.ok;
            A[k] = fp.A;
            R[k] = fp.R;
            sig[k] = fp.sigma;
            RHalf[k] = fp.rHalf;
            RPeak[k] = fp.rPeak;
            chi2[k] = fp.chi2n;
            chi2D[k] = fd.chi2n;
            RD[k] = fd.R;
            rough[k] = fp.roughness;
            exR[k] = exc.Ex(R[k], theta, rpx);
            exRHalf[k] = exc.Ex(RHalf[k], theta, rpx);
        }
        out->Fill();
        if(++nDone % 2000 == 0)
            std::cout << "  processed " << nDone << " events\n";
    }
    std::cout << "Fitted " << nDone << " events\n";
    fout.cd();
    out->Write();
    fout.Close();
}
