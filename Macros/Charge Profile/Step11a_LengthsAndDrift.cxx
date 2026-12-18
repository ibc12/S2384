// =============================================================================
// Step11a_LengthsAndDrift.cxx
// -----------------------------------------------------------------------------
// Per-event quantities for Step 11 (all L1 events of the filtered skim):
//
// (A) RawTL converted to mm (user request): the SAME definition as ActRoot
//     MergerDetector::TrackLengthFromLightIt(false) (first voxel -> last voxel of the
//     sorted light cluster, +0.5 offset, both projected on the fitted line) but with
//     the coordinates in mm (x,y * 2 mm, z * 2.84 mm) and the line scaled accordingly:
//       rawTLchk : replica in raw units (validation against MergerData::fRawTL)
//       rawTLmm  : first -> last voxel in mm, z at the centre of the RebinZ bin
//       rawTLmmF : idem with the fine z of each voxel (Voxel::fZs, 1 time bucket = 0.71 mm)
//       rawTLF   : raw units with the fine z (to separate "units" from "z precision")
//
// (B) Drift / direction observables (test of the diffusion / attachment hypothesis):
//       dEnd    : drift distance (mm from the pad plane) of the far end of the track
//                 = zDrift - zPadPlane(run); zDrift is the PostAnalysis variable
//                 (110 + (zExtreme - zRP) * driftFactor) and zPadPlane(run) is the lower
//                 edge of its distribution (L1PID/Outputs/zDrift_cut_perRun.dat, meanStart)
//       dVtx    : drift distance of the vertex (= 110 - zPadPlane(run), beam height; the
//                 L1 time reference is the TPC itself, so the absolute vertex height is not
//                 measured event by event)
//       per third of the visible track (f = 0-1/3, 1/3-2/3, 2/3-1 from first to last voxel):
//         wQ[i]  : charge-weighted RMS of the transverse distance (in the pad plane) of the
//                  voxels to the xy projection of the fitted line (mm)  -> diffusion probe
//         nV[i], nS[i], Q[i] : voxels, saturated voxels, charge
//         dSeg[i]: mean drift distance of the voxels of the segment (mm)
//       qMax    : largest voxel (pad) charge
//       Lxy, Lz : extent of the cluster along the xy direction of the line (pads only) and in z
// Output: ./Outputs/step11_lengths.root (tree "L")
// Usage : root -l -b -q 'Step11a_LengthsAndDrift.cxx+O'
// =============================================================================
#include "ActMergerData.h"

#include "TFile.h"
#include "TTree.h"

#include <fstream>
#include <iostream>
#include <map>
#include <sstream>

#include "ChargeProfileUtils.h"

void Step11a_LengthsAndDrift()
{
    // per-run pad-plane position in the zDrift scale
    std::map<int, double> zPad;
    {
        std::ifstream f("../L1PID/Outputs/zDrift_cut_perRun.dat");
        std::string line;
        while(std::getline(f, line))
        {
            if(line.empty() || line[0] == '#')
                continue;
            std::istringstream is(line);
            int r;
            double ms, ss, me, se;
            if(is >> r >> ms >> ss >> me >> se)
                zPad[r] = ms;
        }
        std::cout << "zDrift edges for " << zPad.size() << " runs\n";
    }

    TFile fin(CP::kSkimFile);
    auto* t = (TTree*)fin.Get("L1");
    ActRoot::MergerData* m = nullptr;
    std::vector<float>*vx = 0, *vy = 0, *vz = 0, *vzf = 0, *vq = 0, *lp = 0, *ld = 0;
    std::vector<bool>* vs = 0;
    float zDrift;
    t->SetBranchAddress("MergerData", &m);
    t->SetBranchAddress("vx", &vx);
    t->SetBranchAddress("vy", &vy);
    t->SetBranchAddress("vz", &vz);
    t->SetBranchAddress("vzf", &vzf);
    t->SetBranchAddress("vq", &vq);
    t->SetBranchAddress("vsat", &vs);
    t->SetBranchAddress("linePoint", &lp);
    t->SetBranchAddress("lineDir", &ld);
    t->SetBranchAddress("zDrift", &zDrift);

    TFile fout("./Outputs/step11_lengths.root", "recreate");
    TTree out("L", "RawTL in mm and drift observables");
    int run, entry;
    float rawTL, rawTLchk, rawTLmm, rawTLmmF, rawTLF, uz, eps, dEnd, dVtx, qMax, Qtot;
    float wQ[3], Qs[3], dSeg[3], Lxy, Lz;
    int nV[3], nS[3];
    out.Branch("run", &run);
    out.Branch("entry", &entry);
    out.Branch("rawTL", &rawTL);
    out.Branch("rawTLchk", &rawTLchk);
    out.Branch("rawTLmm", &rawTLmm);
    out.Branch("rawTLmmF", &rawTLmmF);
    out.Branch("rawTLF", &rawTLF);
    out.Branch("uz", &uz);
    out.Branch("eps", &eps);
    out.Branch("Qtot", &Qtot);
    out.Branch("dEnd", &dEnd);
    out.Branch("dVtx", &dVtx);
    out.Branch("qMax", &qMax);
    out.Branch("Lxy", &Lxy);
    out.Branch("Lz", &Lz);
    out.Branch("wQ", wQ, "wQ[3]/F");
    out.Branch("Q", Qs, "Q[3]/F");
    out.Branch("dSeg", dSeg, "dSeg[3]/F");
    out.Branch("nV", nV, "nV[3]/I");
    out.Branch("nS", nS, "nS[3]/I");

    using V3 = CP::XYZVector;
    using P3 = CP::XYZPoint;
    int nBadChk = 0, nDone = 0;
    for(Long64_t i = 0; i < t->GetEntries(); i++)
    {
        t->GetEntry(i);
        if(vx->size() < 5)
            continue;
        run = m->fRun;
        entry = m->fEntry;
        rawTL = m->fLight.fRawTL;
        Qtot = m->fLight.fQtotal;
        size_t n = vx->size();
        // first / last voxel as in ActRoot (Cluster::SortAlongDir: order of the projection on the
        // line in RAW units, +0.5 offset); the skim keeps the voxels unsorted
        size_t jF = 0, jL = 0;
        {
            V3 ur(ld->at(0), ld->at(1), ld->at(2));
            ur = ur.Unit();
            double pmin = 1e9, pmax = -1e9;
            for(size_t j = 0; j < n; j++)
            {
                double p = (vx->at(j) + 0.5) * ur.X() + (vy->at(j) + 0.5) * ur.Y() + (vz->at(j) + 0.5) * ur.Z();
                if(p < pmin)
                {
                    pmin = p;
                    jF = j;
                }
                if(p > pmax)
                {
                    pmax = p;
                    jL = j;
                }
            }
        }
        // length between first and last voxel projected on a line, with scale factors (sxy, sz)
        auto len = [&](double sxy, double sz, bool fine)
        {
            V3 u(ld->at(0) * sxy, ld->at(1) * sxy, ld->at(2) * sz);
            u = u.Unit();
            auto pos = [&](size_t j)
            {
                double zc = fine ? (vz->at(j) + vzf->at(j)) : (vz->at(j) + 0.5);
                return P3((vx->at(j) + 0.5) * sxy, (vy->at(j) + 0.5) * sxy, zc * sz);
            };
            return std::abs((pos(jL) - pos(jF)).Dot(u));
        };
        rawTLchk = len(1, 1, false);
        rawTLF = len(1, 1, true);
        rawTLmm = len(CP::kPad, CP::kDriftFactor, false);
        rawTLmmF = len(CP::kPad, CP::kDriftFactor, true);
        if(std::abs(rawTLchk - rawTL) > 0.01 * rawTL + 0.01)
            nBadChk++;

        // geometry in mm (same conventions as Step2)
        auto tr = CP::BuildTrack(*m, *vx, *vy, *vz, *vq, *vs, *lp, *ld);
        uz = tr.u.Z();
        eps = tr.eps;
        // drift distances
        auto it = zPad.find(run);
        double zp = it != zPad.end() ? it->second : -8.8;
        // far voxel = largest distance from the RP (as zDrift); its drift = zDrift - zp
        size_t jFar = 0;
        double dmax = -1;
        for(size_t j = 0; j < n; j++)
        {
            double d = (tr.pos[j] - tr.rp).R();
            if(d > dmax)
            {
                dmax = d;
                jFar = j;
            }
        }
        dEnd = zDrift - zp;
        dVtx = 110 - zp;
        auto drift = [&](size_t j) { return dEnd + (tr.pos[j].Z() - tr.pos[jFar].Z()); };
        // transverse distance in the pad plane to the xy projection of the line
        V3 uxy(tr.u.X(), tr.u.Y(), 0);
        double nxy = uxy.R();
        uxy = nxy > 1e-6 ? uxy / nxy : V3(1, 0, 0);
        P3 p0 = tr.rpOnLine;
        double smin = 1e9, smax = -1e9;
        std::vector<double> s(n);
        for(size_t j = 0; j < n; j++)
        {
            s[j] = (tr.pos[j] - p0).Dot(tr.u);
            smin = std::min(smin, s[j]);
            smax = std::max(smax, s[j]);
        }
        // extents of the cluster: in the pad plane along the xy direction of the line (pads only,
        // no time information) and in z (peak times only)
        {
            double a0 = 1e9, a1 = -1e9, z0 = 1e9, z1 = -1e9;
            for(size_t j = 0; j < n; j++)
            {
                double a = (tr.pos[j] - p0).X() * uxy.X() + (tr.pos[j] - p0).Y() * uxy.Y();
                a0 = std::min(a0, a);
                a1 = std::max(a1, a);
                z0 = std::min(z0, tr.pos[j].Z());
                z1 = std::max(z1, tr.pos[j].Z());
            }
            Lxy = a1 - a0;
            Lz = z1 - z0;
        }
        double sw[3] {}, swd2[3] {}, sd[3] {};
        for(int k = 0; k < 3; k++)
        {
            nV[k] = nS[k] = 0;
            Qs[k] = 0;
        }
        qMax = 0;
        for(size_t j = 0; j < n; j++)
        {
            double f = smax > smin ? (s[j] - smin) / (smax - smin) : 0;
            int k = std::min(2, (int)(f * 3));
            V3 d = tr.pos[j] - p0;
            double dperp = d.X() * uxy.Y() - d.Y() * uxy.X();
            double q = tr.q[j];
            sw[k] += q;
            swd2[k] += q * dperp * dperp;
            sd[k] += drift(j);
            nV[k]++;
            nS[k] += tr.sat[j];
            Qs[k] += q;
            qMax = std::max<float>(qMax, q);
        }
        for(int k = 0; k < 3; k++)
        {
            wQ[k] = sw[k] > 0 ? std::sqrt(swd2[k] / sw[k]) : -1;
            dSeg[k] = nV[k] ? sd[k] / nV[k] : -1;
        }
        out.Fill();
        nDone++;
    }
    std::cout << "Events: " << nDone << "  |rawTLchk - fRawTL| > 1 %: " << nBadChk << '\n';
    fout.cd();
    out.Write();
}
