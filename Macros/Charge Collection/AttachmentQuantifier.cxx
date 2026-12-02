// If heavy attachment is produced in the gas, we should see a strong dependence of the Qave on the final point of the
// light particle in the gas. The more distance to the pad plane, the more attachment should happen.

#include "ActCutsManager.h"
#include "ActDataManager.h"
#include "ActKinematics.h"
#include "ActMergerData.h"
#include "ActModularData.h"
#include "ActTypes.h"

#include "ROOT/RDataFrame.hxx"
#include "ROOT/TThreadedObject.hxx"

#include "TCanvas.h"
#include "TH2.h"
#include "TH2D.h"
#include "TString.h"

#include <fstream>
#include <map>
#include <string>

#include "../../PrettyStyle.C"

void AttachmentQuantifier()
{
    // For this macro we are going to get the 11Li L1 data.
    std::string beam {"11Li"};
    auto inFile {TString::Format("../../PostAnalysis/Outputs/tree_preprocess_F_%s.root", beam.c_str())};

    // RDataFrame
    ROOT::EnableImplicitMT();
    ROOT::RDataFrame df {"PreProcessed_Tree", inFile};

    auto df_L1 = df.Filter(
        [](ActRoot::MergerData& m, ActRoot::ModularData& mod)
        {
            if(mod.Get("GATCONF") == 8)
                return true;
            else
                return false;
        },
        {"MergerData", "ModularData"});

    // Plot the zDrift and Qave distribution for L1 events
    auto hZDrift =
        df_L1.Histo1D({"hZDrift", "Z Drift distribution for L1 events;Z Drift [mm];Counts", 100, -20, 270}, "zDrift");
    auto hQave =
        df_L1.Histo1D({"hQave", "Average charge distribution for L1 events;Q_{ave} [a.u.];Counts", 100, 0, 3000},
                      "MergerData.fLight.fQave");
    // Now the correlation
    auto hZDriftQave = df_L1.Histo2D(
        {"hZDriftQave", "Z Drift vs Qave for L1 events;Z Drift [mm];Q_{ave} [a.u.]", 100, -20, 270, 100, 0, 3000},
        "zDrift", "MergerData.fLight.fQave");

    // Now the correlation with Qtotal
    auto hZDriftQtotal =
        df_L1.Histo2D({"hZDriftQtotal", "Z Drift vs Qtotal for L1 events;Z Drift [mm];Q_{total} [a.u.]", 100, -20, 270,
                       100, 0, 300000},
                      "zDrift", "MergerData.fLight.fQtotal");

    auto* c0 {new TCanvas {"c0", "Attachment quantifier canvas 0"}};
    c0->Divide(2, 2);
    c0->cd(1);
    hZDrift->DrawClone();
    c0->cd(2);
    hQave->DrawClone();
    c0->cd(3);
    hZDriftQave->DrawClone("colz");
    c0->cd(4);
    hZDriftQtotal->DrawClone("colz");
}