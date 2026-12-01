// MakeFrescoInputs.C
//
// Generates FRESCO inputs (ADWA prior, d(7Li,p)8Li) for a list of 8Li excitation energies, starting from a
// template input (the Ex = 3 MeV, p3/2 one).  For every Ex and every orbital it writes
//
//        <outDir>/<FR or ZR>/Ex_<Ex>/<J><parity>/<orbital>/fresco.in        e.g.
//        fresco_scan/FR/Ex_3.000/3+/p32/fresco.in
//
// (FR and ZR go to separate subfolders, each one with its own manifest.csv)
//
// and changes ONLY:
//   * first line (title)
//   * qval                              = Q0 - Ex
//   * jt of the 8Li state                = each J of finalJ (2, 3, 4 ...); the parity is the one of the orbital (see
//   bandt)
//     (J values that cannot be built from 7Li(3/2) + orbital are skipped)
//   * be of the neutron overlap (kind=0) = Sn - Ex          (negative = unbound)
//   * l, j of that overlap                                   (orbital)
//   * bandt of the 8Li state             = parity(7Li 3/2-) x (-1)^l  -> p3/2: +1 (3+), d5/2: -1 (3-)
//   * kp=2 (KD p+8Li) and kp=5 (KD remanent 7Li+p): type=1 p1..p6 and type=2 p4..p6, computed with PhysOMP
//     (3 decimals, trailing zeros trimmed, like the template) at the equivalent energy of each Ex (the geometry/rc of
//     the template header lines is not touched, but a warning is printed if the header rc differs from the library one)
//   * p1 (depth) of &POT kp=3 type=1 (n+7Li potential of the overlap), read from the table written by
//     search_depths() for the (l, j) of the orbital and interpolated in Ex (see DepthTable). The search criterion
//     ("inflexion" or "90") and the branch (rama) are selectable in the macro settings.
//     Not touched for bound overlaps (be > 0): there FRESCO adjusts the depth itself (isc=1).
//   * er of the overlap (bin size) = factor(Gamma) x Gamma, with Gamma (MeV) from the same table, interpolated in Ex
//     (log-interpolation). Default factor: 30 if Gamma < 1e-2, 10 if < 1e-1, 6 if < 1, 3 otherwise (binFromGamma).
//     The sign of er is kept from the template. Overrides shiftEr.
//   * transfer model (model): FiniteRange = the template as it is; ZeroRange = &FRESCO gets inh=2, complexbins=T,
//     rmatch=200 and rsp=200 (written right after rmatch); every &COUPLING with kind=7 becomes kind=6 (ZR-LEA) with
//     ip1=0 written right after kind (post: the only form allowed in ZR).
//   * optional (off by default): er of the overlap shifted by the same amount as be  (shiftEr)
//
// After writing the inputs the macro can also (settings in MakeFrescoInputs()):
//   * copy fort.4 (external adiabatic potential, from the macro folder) into every input folder   (copyFort4)
//   * run "fresco < fresco.in > fresco.out" inside every folder, nJobs at a time                (runFresco)
//   * before writing each input, delete the old fresco.in / fresco.out / fresco.err / fort.N (except fort.4)
//     of that folder, so a failed calculation never leaves results of a previous run               (cleanOld)
//
// The OMP numbers are read from the members of PhysOMP::KoningDelaroche (see KDParams).
//
// Needs C++17 (std::filesystem, std::optional).

#include "ActKinematics.h"
#include "ActParticle.h"

#include "PhysOMP.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <vector>

namespace FrescoGen
{
struct Orbital
{
    std::string name; // used for the folder and the title, e.g. "p32"
    int l;
    double j;
};

// ----------------------------------------------------------------------------- text helpers
inline bool IsWordChar(char c)
{
    return std::isalnum(static_cast<unsigned char>(c)) || c == '_';
}

inline std::string Fmt(double v, int prec)
{
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*f", prec, v);
    return buf;
}

// 3 decimals with trailing zeros removed, as in the template (0.77, 1.101, 57.348)
inline std::string FmtTrim(double v, int prec = 3)
{
    auto s = Fmt(v, prec);
    if(s.find('.') != std::string::npos)
    {
        s.erase(s.find_last_not_of('0') + 1);
        if(s.back() == '.')
            s.pop_back();
    }
    return s;
}

inline std::string Lower(std::string s)
{
    std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return std::tolower(c); });
    return s;
}

// line (ignoring leading blanks, case-insensitive) starts with prefix, e.g. "&pot"
inline bool StartsWith(const std::string& line, const std::string& prefix)
{
    auto b = line.find_first_not_of(" \t");
    if(b == std::string::npos)
        return false;
    return Lower(line.substr(b, prefix.size())) == prefix;
}

inline bool EndsWithSlash(const std::string& line)
{
    auto e = line.find_last_not_of(" \t\r");
    return e != std::string::npos && line[e] == '/';
}

struct KeyPos
{
    size_t key {}, valBeg {}, valEnd {};
};

// Finds "key = number" with key as a whole word (so "l" does not match "lmax=" or "Overlap")
inline std::optional<KeyPos> FindKey(const std::string& s, const std::string& key)
{
    size_t pos = 0;
    while((pos = s.find(key, pos)) != std::string::npos)
    {
        bool leftOk = (pos == 0) || !IsWordChar(s[pos - 1]);
        size_t k = pos + key.size();
        while(k < s.size() && (s[k] == ' ' || s[k] == '\t'))
            ++k;
        if(leftOk && k < s.size() && s[k] == '=')
        {
            ++k;
            while(k < s.size() && (s[k] == ' ' || s[k] == '\t'))
                ++k;
            size_t e = k;
            while(e < s.size() && (std::isdigit(static_cast<unsigned char>(s[e])) || s[e] == '-' || s[e] == '+' ||
                                   s[e] == '.' || s[e] == 'e' || s[e] == 'E'))
                ++e;
            if(e > k)
                return KeyPos {pos, k, e};
        }
        ++pos;
    }
    return std::nullopt;
}

inline std::optional<double> GetNum(const std::string& s, const std::string& key)
{
    auto p = FindKey(s, key);
    if(!p)
        return std::nullopt;
    return std::stod(s.substr(p->valBeg, p->valEnd - p->valBeg));
}

inline bool SetKey(std::string& s, const std::string& key, const std::string& value)
{
    auto p = FindKey(s, key);
    if(!p)
        return false;
    s.replace(p->valBeg, p->valEnd - p->valBeg, value);
    return true;
}

inline bool DelKey(std::string& s, const std::string& key)
{
    auto p = FindKey(s, key);
    if(!p)
        return false;
    size_t e = p->valEnd;
    while(e < s.size() && (s[e] == ' ' || s[e] == '\t'))
        ++e;
    s.erase(p->key, e - p->key);
    return true;
}

// Same, but over a multi-line namelist statement lines[i0..i1] (first line where the key is found)
inline void
SetInRange(std::vector<std::string>& L, size_t i0, size_t i1, const std::string& key, const std::string& value)
{
    for(size_t i = i0; i <= i1; ++i)
        if(SetKey(L[i], key, value))
            return;
    throw std::runtime_error("key '" + key + "' not found in statement starting at: " + L[i0]);
}

inline std::optional<double> GetInRange(const std::vector<std::string>& L, size_t i0, size_t i1, const std::string& key)
{
    for(size_t i = i0; i <= i1; ++i)
        if(auto v = GetNum(L[i], key))
            return v;
    return std::nullopt;
}

inline void DelInRange(std::vector<std::string>& L, size_t i0, size_t i1, const std::string& key)
{
    for(size_t i = i0; i <= i1; ++i)
        if(DelKey(L[i], key))
            return;
}

inline size_t StatementEnd(const std::vector<std::string>& L, size_t i)
{
    while(i + 1 < L.size() && !EndsWithSlash(L[i]))
        ++i;
    return i;
}

// ----------------------------------------------------------------------------- PhysOMP output capture
struct OMPNumbers
{
    double rc {};
    std::array<double, 6> vol {};  // type=1: Vr rv av Wv rw aw
    std::array<double, 6> surf {}; // type=2: 0 0 0 Ws rs as
};

// Reads the parameters directly from the protected members of PhysOMP::KoningDelaroche (frc, fVr, frv, ...)
// instead of parsing the text printed by GetFrescoOutput.
struct KDParams : public PhysOMP::KoningDelaroche
{
    KDParams(int Z, int A, double energy) : PhysOMP::KoningDelaroche(Z, A, energy) {}

    OMPNumbers Get() const
    {
        OMPNumbers r;
        r.rc = frc;
        r.vol = {fVr, frv, fav, fWv, frw, faw}; // type=1: Vr rv av Wv rw aw
        r.surf = {0., 0., 0., fWs, frs, fas};   // type=2: 0 0 0 Ws rs as
        return r;
    }
};

// Replaces the numbers of potential kp in the template lines
inline void SetPot(std::vector<std::string>& L, int kp, const OMPNumbers& n, const std::string& label,
                   std::vector<std::string>& warns)
{
    bool did1 {}, did2 {};
    for(auto& l : L)
    {
        if(!StartsWith(l, "&pot"))
            continue;
        auto k = GetNum(l, "kp");
        if(!k || static_cast<int>(std::lround(*k)) != kp)
            continue;
        auto t = GetNum(l, "type");
        if(!t)
        {
            // header line (ap, at, rc): left untouched; just check rc
            auto rc = GetNum(l, "rc");
            if(rc && std::abs(*rc - n.rc) > 2e-3)
                warns.push_back(label + ": template rc=" + Fmt(*rc, 3) + " differs from PhysOMP rc=" + Fmt(n.rc, 4));
            continue;
        }
        int type = static_cast<int>(std::lround(*t));
        if(type == 1)
        {
            for(int i = 0; i < 6; ++i)
                if(!SetKey(l, "p" + std::to_string(i + 1), FmtTrim(n.vol[i])))
                    throw std::runtime_error(label + ": p" + std::to_string(i + 1) + " missing in: " + l);
            did1 = true;
        }
        else if(type == 2)
        {
            for(int i = 3; i < 6; ++i)
                if(!SetKey(l, "p" + std::to_string(i + 1), FmtTrim(n.surf[i])))
                    throw std::runtime_error(label + ": p" + std::to_string(i + 1) + " missing in: " + l);
            did2 = true;
        }
    }
    if(!did1 || !did2)
        throw std::runtime_error(label + ": template lacks &POT kp=" + std::to_string(kp) + " type=1 and/or type=2");
}

// Replaces ONLY p1 of &POT kp=<kp> type=1 (depth of the well)
inline void SetDepth(std::vector<std::string>& L, int kp, double depth, const std::string& label)
{
    for(auto& l : L)
    {
        if(!StartsWith(l, "&pot"))
            continue;
        auto k = GetNum(l, "kp");
        if(!k || static_cast<int>(std::lround(*k)) != kp)
            continue;
        auto t = GetNum(l, "type");
        if(!t || static_cast<int>(std::lround(*t)) != 1)
            continue;
        if(!SetKey(l, "p1", FmtTrim(depth, 4)))
            throw std::runtime_error(label + ": p1 missing in: " + l);
        return;
    }
    throw std::runtime_error(label + ": template lacks &POT kp=" + std::to_string(kp) + " type=1");
}

// ----------------------------------------------------------------------------- depths from search_depths()
enum class DepthCriterion
{
    Inflexion, // "inflexion": max d(delta)/dE
    Cross90    // "90": delta = 90 deg
};

enum class Extrapolation
{
    Clamp, // outside the tabulated Ex range: use the closest point
    Linear // outside the tabulated Ex range: extend the line through the two closest points
};

inline std::string CriterionName(DepthCriterion c)
{
    return c == DepthCriterion::Inflexion ? "inflexion" : "90";
}

struct DepthPoint
{
    double ex {}, p1 {}, eObj {}, eRes {}, gamma {};
};

struct DepthResult
{
    double p1 {};
    double gamma {}; // MeV
    std::string how; // "table", "interpolated ...", "extrapolated ...", "clamped ..."
    std::vector<std::string> warns;
};

// Table written by search_depths(). Columns (lines starting with '#' are ignored):
//   criterio L j Ex E_obj rama p1 E_res Gamma E_otro_criterio
// For each (criterio, L, j, rama) the points p1(Ex) are stored sorted by Ex.
class DepthTable
{
public:
    size_t Read(const std::string& path)
    {
        std::ifstream f(path);
        if(!f)
            throw std::runtime_error("Cannot open depth table " + path);
        std::string line;
        size_t nRead {}, nBad {};
        while(std::getline(f, line))
        {
            if(!line.empty() && line.back() == '\r')
                line.pop_back();
            auto b = line.find_first_not_of(" \t");
            if(b == std::string::npos || line[b] == '#')
                continue;
            // read as strings: operator>> does not parse "nan"
            std::istringstream iss(line);
            std::string crit, sL, sj, sEx, sEobj, sRama, sP1, sEres, sGamma;
            if(!(iss >> crit >> sL >> sj >> sEx >> sEobj >> sRama >> sP1 >> sEres >> sGamma))
            {
                ++nBad;
                continue;
            }
            try
            {
                int l = std::stoi(sL);
                double j = std::stod(sj);
                int rama = std::stoi(sRama);
                DepthPoint p;
                p.ex = std::stod(sEx);
                p.eObj = std::stod(sEobj);
                p.p1 = std::stod(sP1);
                p.eRes = std::stod(sEres);
                p.gamma = std::stod(sGamma);
                fData[Key {Lower(crit), l, TwoJ(j), rama}].push_back(p);
                ++nRead;
            }
            catch(const std::exception&)
            {
                ++nBad;
            }
        }
        for(auto& [k, v] : fData)
            std::sort(v.begin(), v.end(), [](const DepthPoint& a, const DepthPoint& b) { return a.ex < b.ex; });
        if(nBad)
            std::cerr << "DepthTable: " << nBad << " malformed lines skipped in " << path << std::endl;
        return nRead;
    }

    // p1 for (criterion, l, j, branch) at the excitation energy ex. Throws if the table cannot provide it.
    DepthResult
    Get(DepthCriterion crit, int l, double j, int branch, double ex, Extrapolation extrap, double maxDeltaE) const
    {
        const std::string tag {"criterion=" + CriterionName(crit) + " L=" + std::to_string(l) + " j=" + Fmt(j, 1) +
                               " branch=" + std::to_string(branch)};
        auto it = fData.find(Key {CriterionName(crit), l, TwoJ(j), branch});
        if(it == fData.end())
            throw std::runtime_error("no depths in the table for " + tag);
        const auto& v = it->second;

        DepthResult r;
        // warn if the point does not really sit at the target energy
        auto check = [&](const DepthPoint& p)
        {
            if(std::isfinite(p.eRes) && std::abs(p.eRes - p.eObj) > maxDeltaE)
                r.warns.push_back("table point Ex=" + Fmt(p.ex, 3) + " (" + tag + "): E_res=" + Fmt(p.eRes, 4) +
                                  " differs from E_obj=" + Fmt(p.eObj, 4));
        };

        for(const auto& p : v)
            if(std::abs(p.ex - ex) < 1e-4)
            {
                check(p);
                r.p1 = p.p1;
                r.gamma = p.gamma;
                r.how = "table";
                return r;
            }
        if(v.size() < 2)
            throw std::runtime_error("only one point in the table for " + tag +
                                     ": cannot interpolate to Ex=" + Fmt(ex, 3));

        const DepthPoint* a {};
        const DepthPoint* b {};
        const double exMin {v.front().ex}, exMax {v.back().ex};
        if(ex < exMin || ex > exMax)
        {
            const bool low {ex < exMin};
            const std::string range {"[" + Fmt(exMin, 3) + ", " + Fmt(exMax, 3) + "]"};
            if(extrap == Extrapolation::Clamp)
            {
                const auto& p = low ? v.front() : v.back();
                check(p);
                r.p1 = p.p1;
                r.gamma = p.gamma;
                r.how = "clamped to Ex=" + Fmt(p.ex, 3);
                r.warns.push_back("Ex=" + Fmt(ex, 3) + " outside the table range " + range + " (" + tag +
                                  "): depth clamped to the closest point");
                return r;
            }
            a = low ? &v[0] : &v[v.size() - 2];
            b = low ? &v[1] : &v[v.size() - 1];
            r.how = "extrapolated from Ex=" + Fmt(a->ex, 3) + ", " + Fmt(b->ex, 3);
            r.warns.push_back("Ex=" + Fmt(ex, 3) + " outside the table range " + range + " (" + tag +
                              "): depth linearly EXTRAPOLATED");
        }
        else
        {
            auto up = std::upper_bound(v.begin(), v.end(), ex, [](double x, const DepthPoint& p) { return x < p.ex; });
            b = &*up; // exists: ex < exMax (ex == exMax was an exact match)
            a = b - 1;
            r.how = "interpolated between Ex=" + Fmt(a->ex, 3) + ", " + Fmt(b->ex, 3);
        }
        check(*a);
        check(*b);
        const double dx {b->ex - a->ex};
        const double t {std::abs(dx) < 1e-12 ? 0. : (ex - a->ex) / dx};
        r.p1 = a->p1 + t * (b->p1 - a->p1);
        // widths change by orders of magnitude and cannot be negative: interpolate log(Gamma)
        if(a->gamma > 0 && b->gamma > 0)
            r.gamma = std::exp(std::log(a->gamma) + t * (std::log(b->gamma) - std::log(a->gamma)));
        else
            r.gamma = a->gamma + t * (b->gamma - a->gamma);
        return r;
    }

private:
    using Key = std::tuple<std::string, int, int, int>; // criterion, L, 2j, branch
    static int TwoJ(double j) { return static_cast<int>(std::lround(2. * j)); }
    std::map<Key, std::vector<DepthPoint>> fData;
};

// ----------------------------------------------------------------------------- finite range / zero range
enum class TransferModel
{
    FiniteRange, // the template as it is (&COUPLING kind=7)
    ZeroRange    // ZR-LEA: inh=2, complexbins=T in &FRESCO; &COUPLING kind=6, ip1=0
};

inline std::string ModelName(TransferModel m)
{
    return m == TransferModel::FiniteRange ? "FR" : "ZR";
}

// Like FindKey, but for any value (not only numbers, e.g. complexbins=T) and with the key case-insensitive.
// The value ends at a blank, ',' or '/'.
inline std::optional<KeyPos> FindKeyToken(const std::string& s, const std::string& key)
{
    const auto ls = Lower(s);
    size_t pos = 0;
    while((pos = ls.find(key, pos)) != std::string::npos)
    {
        bool leftOk = (pos == 0) || !IsWordChar(ls[pos - 1]);
        size_t k = pos + key.size();
        while(k < ls.size() && (ls[k] == ' ' || ls[k] == '\t'))
            ++k;
        if(leftOk && k < ls.size() && ls[k] == '=')
        {
            ++k;
            while(k < ls.size() && (ls[k] == ' ' || ls[k] == '\t'))
                ++k;
            size_t e = k;
            while(e < ls.size() && ls[e] != ' ' && ls[e] != '\t' && ls[e] != ',' && ls[e] != '/')
                ++e;
            if(e > k)
                return KeyPos {pos, k, e};
        }
        ++pos;
    }
    return std::nullopt;
}

// Sets key=value in the namelist statement lines[i0..i1]; if the key is not there, adds it at the end of the
// statement (before the closing '/')
inline void
SetOrAddToken(std::vector<std::string>& L, size_t i0, size_t i1, const std::string& key, const std::string& value)
{
    for(size_t i = i0; i <= i1; ++i)
        if(auto p = FindKeyToken(L[i], key))
        {
            L[i].replace(p->valBeg, p->valEnd - p->valBeg, value);
            return;
        }
    auto& last = L[i1];
    const std::string add {key + "=" + value};
    if(EndsWithSlash(last))
    {
        auto slash = last.find_last_of('/');
        std::string head = last.substr(0, slash);
        head.erase(head.find_last_not_of(" \t") + 1);
        last = head + " " + add + " /";
    }
    else
        last += " " + add;
}

// Removes "key=value" (and the blanks after it) from the statement lines[i0..i1], if it is there
inline void RemoveToken(std::vector<std::string>& L, size_t i0, size_t i1, const std::string& key)
{
    for(size_t i = i0; i <= i1; ++i)
        if(auto p = FindKeyToken(L[i], key))
        {
            size_t e = p->valEnd;
            while(e < L[i].size() && (L[i][e] == ' ' || L[i][e] == '\t'))
                ++e;
            L[i].erase(p->key, e - p->key);
            return;
        }
}

// Writes " text" right after the value of afterKey (e.g. "ip1=0" right after "kind=6"). False if afterKey is missing
inline bool
InsertAfter(std::vector<std::string>& L, size_t i0, size_t i1, const std::string& afterKey, const std::string& text)
{
    for(size_t i = i0; i <= i1; ++i)
        if(auto p = FindKeyToken(L[i], afterKey))
        {
            L[i].insert(p->valEnd, " " + text);
            return true;
        }
    return false;
}

// FR -> ZR (LEA): &FRESCO gets inh=2, complexbins=T, rmatch and rsp (right after rmatch); the &COUPLING kind=7
// become kind=6 with ip1=0 (post) right after kind
inline void ApplyZeroRange(std::vector<std::string>& L, double rmatch, double rsp)
{
    size_t f0 = L.size();
    for(size_t i = 0; i < L.size(); ++i)
        if(StartsWith(L[i], "&fresco"))
        {
            f0 = i;
            break;
        }
    if(f0 == L.size())
        throw std::runtime_error("no &FRESCO namelist in template");
    const size_t f1 = StatementEnd(L, f0);
    SetOrAddToken(L, f0, f1, "inh", "2");
    SetOrAddToken(L, f0, f1, "complexbins", "T");
    SetOrAddToken(L, f0, f1, "rmatch", FmtTrim(rmatch));
    RemoveToken(L, f0, f1, "rsp");
    InsertAfter(L, f0, f1, "rmatch", "rsp=" + FmtTrim(rsp)); // rmatch exists: it was just set

    int nCoupling {};
    for(size_t i = 0; i < L.size(); ++i)
        if(StartsWith(L[i], "&coupling"))
        {
            const size_t e = StatementEnd(L, i);
            auto kind = GetInRange(L, i, e, "kind");
            if(kind && std::lround(*kind) == 7)
            {
                SetInRange(L, i, e, "kind", "6");
                RemoveToken(L, i, e, "ip1");
                InsertAfter(L, i, e, "kind", "ip1=0"); // right to the right of kind
                ++nCoupling;
            }
            i = e;
        }
    if(nCoupling == 0)
        throw std::runtime_error("ZR requested but the template has no &COUPLING with kind=7");
}

// ----------------------------------------------------------------------------- running FRESCO
// "cd <dir> && fresco < fresco.in > fresco.out 2> fresco.err": every input runs in its own folder, so the
// files FRESCO writes (fort.N) stay there and fort.4 is found. Returns the exit status of the shell.
inline int RunFresco(const std::string& exe, const std::string& dir)
{
    const std::string cmd {"cd \"" + dir + "\" && " + exe + " < fresco.in > fresco.out 2> fresco.err"};
    return std::system(cmd.c_str());
}

inline bool NonEmptyFile(const std::string& path)
{
    std::error_code ec;
    auto sz = std::filesystem::file_size(path, ec);
    return !ec && sz > 0;
}

// Removes what a previous run left in a folder: fresco.in, fresco.out, fresco.err and every fort.N except fort.4
// (fort.4 is an input: the external adiabatic potential). Returns the number of files removed.
inline int CleanFolder(const std::string& dir)
{
    namespace fs = std::filesystem;
    std::error_code ec;
    if(!fs::is_directory(dir, ec))
        return 0;
    std::vector<fs::path> old;
    for(const auto& e : fs::directory_iterator(dir, ec))
    {
        if(!e.is_regular_file())
            continue;
        const auto name = e.path().filename().string();
        if(name == "fresco.in" || name == "fresco.out" || name == "fresco.err" ||
           (name.rfind("fort.", 0) == 0 && name != "fort.4"))
            old.push_back(e.path());
    }
    for(const auto& f : old)
        fs::remove(f, ec);
    return static_cast<int>(old.size());
}

// Runs FRESCO in all the folders, nJobs at a time (nJobs = 1: sequential, no threads are created)
inline void RunAll(const std::vector<std::string>& dirs, const std::string& exe, int nJobs)
{
    using Clock = std::chrono::steady_clock;
    std::atomic<size_t> next {0};
    std::atomic<int> nOk {0}, nFail {0};
    std::mutex mtx;
    const size_t n {dirs.size()};

    auto worker = [&]()
    {
        while(true)
        {
            size_t i = next++;
            if(i >= n)
                break;
            const auto& d = dirs[i];
            auto t0 = Clock::now();
            int rc = RunFresco(exe, d);
            double dt = std::chrono::duration<double>(Clock::now() - t0).count();
            bool ok = (rc == 0) && NonEmptyFile(d + "/fresco.out");
            std::lock_guard<std::mutex> lk(mtx);
            std::cout << "[" << i + 1 << "/" << n << "] " << d << "  "
                      << (ok ? "ok" : "FAILED (status " + std::to_string(rc) + ", see fresco.err)") << "  "
                      << Fmt(dt, 1) << " s" << std::endl;
            ok ? ++nOk : ++nFail;
        }
    };

    nJobs = std::max(1, std::min<int>(nJobs, static_cast<int>(n)));
    std::vector<std::thread> pool;
    for(int j = 1; j < nJobs; ++j)
        pool.emplace_back(worker);
    worker();
    for(auto& t : pool)
        t.join();
    std::cout << "FRESCO: " << nOk << " ok, " << nFail << " failed" << std::endl;
}

// ----------------------------------------------------------------------------- one input
// bin size factor: tiers = {{limit1, factor1}, {limit2, factor2}, ...} with increasing limits (MeV);
// the first tier with Gamma < limit gives the factor, 'last' is used if Gamma is above all the limits
using BinTiers = std::vector<std::pair<double, double>>;

inline double BinFactor(double gamma, const BinTiers& tiers, double last)
{
    for(const auto& [limit, factor] : tiers)
        if(gamma < limit)
            return factor;
    return last;
}

struct Settings
{
    double Q0 {-0.192}; // MeV, Q-value of 7Li(d,p)8Li g.s.
    double Sn {2.032};  // MeV, S_n(8Li)
    bool shiftEr {false};
    TransferModel model {TransferModel::FiniteRange};
    double zrRmatch {200.}; // ZR only: rmatch of &FRESCO
    double zrRsp {200.};    // ZR only: rsp of &FRESCO, written right after rmatch

    // depth (p1) of the n+7Li potential
    bool setDepth {true};
    int kpBind {3}; // kp of the n+7Li potential (kbpot of the overlap)
    DepthCriterion criterion {DepthCriterion::Cross90};
    int branch {1}; // "rama" column of the table (1 = shallowest solution)
    Extrapolation extrap {Extrapolation::Linear};

    // bin size (er of the overlap) from the width Gamma of the same table: er = factor(Gamma) * Gamma
    bool binFromGamma {true};
    BinTiers binTiers {{1e-2, 100.}, {1e-1, 30.}, {1., 10.}}; // {Gamma limit (MeV), factor}: Gamma < limit
    double binFactorLarge {6.};                             // factor if Gamma is above the last limit
    int erSign {0};                                         // 0: keep the sign of er of the template; +1 / -1: force it
    double maxDeltaE {0.05};                                // MeV, warn if |E_res - E_obj| of a table point is larger
};

struct Result
{
    std::string text;
    double qval {}, be {};
    int bandt {};
    bool depthSet {};
    double depth {};
    std::string depthInfo;
    bool binSet {};
    double gamma {}, er {};
    std::vector<std::string> warns;
};

constexpr double jCore {1.5}; // 7Li g.s. 3/2-
constexpr int parityCore {-1};

// parity of the 8Li state built from 7Li(3/2-) + orbital: parityCore x (-1)^l  (p: +, d: -)
inline int FinalParity(const Orbital& orb)
{
    return parityCore * ((orb.l % 2 == 0) ? 1 : -1);
}

// can J be built from 7Li(3/2) + orbital(j)?  |jCore - j| <= J <= jCore + j
inline bool CanCouple(double J, const Orbital& orb)
{
    return J >= std::abs(jCore - orb.j) - 1e-9 && J <= jCore + orb.j + 1e-9;
}

// "3+", "2-", ... (used for the folder of each state)
inline std::string StateLabel(double J, int parity)
{
    char buf[16];
    std::snprintf(buf, sizeof(buf), "%g%s", J, parity > 0 ? "+" : "-");
    return buf;
}

inline Result BuildInput(const std::vector<std::string>& tpl, double ex, const Orbital& orb, double jFinal,
                         const OMPNumbers& kd, const OMPNumbers& rem, const Settings& s, const DepthTable* depths)
{
    Result res;
    auto L = tpl;

    res.qval = s.Q0 - ex;
    res.be = s.Sn - ex;
    res.bandt = FinalParity(orb);

    // qval (exit partition) and bandt (its first &STATES)
    size_t ip = L.size();
    for(size_t i = 0; i < L.size(); ++i)
        if(StartsWith(L[i], "&partition") && FindKey(L[i], "qval"))
        {
            ip = i;
            break;
        }
    if(ip == L.size())
        throw std::runtime_error("no &PARTITION with qval in template");
    SetKey(L[ip], "qval", Fmt(res.qval, 3));
    size_t is = ip + 1;
    while(is < L.size() && !StartsWith(L[is], "&states"))
        ++is;
    if(is == L.size())
        throw std::runtime_error("no &STATES after the exit partition");
    if(!SetKey(L[is], "bandt", std::to_string(res.bandt)))
        throw std::runtime_error("bandt not found in: " + L[is]);
    if(!SetKey(L[is], "jt", Fmt(jFinal, 1)))
        throw std::runtime_error("jt not found in: " + L[is]);
    if(!CanCouple(jFinal, orb))
        res.warns.push_back("J=" + Fmt(jFinal, 1) + " cannot be built from 7Li(3/2) + " + orb.name);

    // title (J^pi from the template's jt and the new parity)
    {
        auto jt = GetNum(L[is], "jt");
        char jbuf[16];
        std::snprintf(jbuf, sizeof(jbuf), "%g", jt ? *jt : 0.);
        auto& t = L[0];
        auto e = t.find_last_not_of(" \t\r;");
        t = t.substr(0, e == std::string::npos ? 0 : e + 1);
        t += "; Ex=" + Fmt(ex, 3) + " MeV, " + orb.name + " (" + jbuf + (res.bandt > 0 ? "+" : "-") + ")";
    }

    // neutron overlap (kind=0)
    size_t i0 = L.size(), i1 = 0;
    for(size_t i = 0; i < L.size(); ++i)
        if(StartsWith(L[i], "&overlap"))
        {
            size_t e = StatementEnd(L, i);
            auto kind = GetInRange(L, i, e, "kind");
            if(kind && std::lround(*kind) == 0)
            {
                i0 = i;
                i1 = e;
                break;
            }
            i = e;
        }
    if(i0 == L.size())
        throw std::runtime_error("no &Overlap with kind=0 in template");
    auto beOld = GetInRange(L, i0, i1, "be");
    SetInRange(L, i0, i1, "l", std::to_string(orb.l));
    SetInRange(L, i0, i1, "j", Fmt(orb.j, 1));
    SetInRange(L, i0, i1, "be", Fmt(res.be, 3));
    if(res.be > 0)
    {
        // bound state: FRESCO adjusts the depth of the TYPE=1 part of kbpot; no continuum settings
        SetInRange(L, i0, i1, "isc", "1");
        for(const auto& k : {"nk", "er", "nfl"})
            DelInRange(L, i0, i1, k);
        res.warns.push_back("Ex < Sn: BOUND overlap generated (isc=1; nk, er, nfl removed) - please check");
    }
    else if(s.shiftEr && beOld)
    {
        if(auto er = GetInRange(L, i0, i1, "er"))
            SetInRange(L, i0, i1, "er", Fmt(*er + (res.be - *beOld), 5));
    }

    // depth of the n+7Li potential and bin size (er) from the search_depths() table (unbound overlaps only)
    if(depths && (s.setDepth || s.binFromGamma))
    {
        if(res.be > 0)
            res.warns.push_back("bound overlap: p1 of kp=" + std::to_string(s.kpBind) +
                                " left as in the template (FRESCO adjusts it) and no bin (er) is set");
        else
        {
            if(auto kb = GetInRange(L, i0, i1, "kbpot"); s.setDepth && kb && std::lround(*kb) != s.kpBind)
                res.warns.push_back("overlap kbpot=" + Fmt(*kb, 0) +
                                    " but the depth is written in kp=" + std::to_string(s.kpBind));
            auto d = depths->Get(s.criterion, orb.l, orb.j, s.branch, ex, s.extrap, s.maxDeltaE);
            res.depthInfo = d.how;
            res.warns.insert(res.warns.end(), d.warns.begin(), d.warns.end());
            if(s.setDepth)
            {
                SetDepth(L, s.kpBind, d.p1, "n+7Li (kp=" + std::to_string(s.kpBind) + ")");
                res.depthSet = true;
                res.depth = d.p1;
            }
            if(s.binFromGamma)
            {
                if(!std::isfinite(d.gamma) || d.gamma <= 0)
                    throw std::runtime_error("Gamma from the table is not valid (" + Fmt(d.gamma, 5) + ") for " +
                                             orb.name + " at Ex=" + Fmt(ex, 3));
                auto erOld = GetInRange(L, i0, i1, "er");
                const int sign {s.erSign != 0 ? (s.erSign > 0 ? 1 : -1) : ((erOld && *erOld < 0) ? -1 : 1)};
                res.gamma = d.gamma;
                res.er = sign * BinFactor(d.gamma, s.binTiers, s.binFactorLarge) * d.gamma;
                SetInRange(L, i0, i1, "er", Fmt(res.er, 5));
                res.binSet = true;
            }
        }
    }

    // OMPs
    SetPot(L, 2, kd, "KD p+8Li (kp=2)", res.warns);
    SetPot(L, 5, rem, "KD remanent 7Li+p (kp=5)", res.warns);

    // transfer model: finite range (template as it is) or zero range
    if(s.model == TransferModel::ZeroRange)
    {
        ApplyZeroRange(L, s.zrRmatch, s.zrRsp);
        L[0] += " [ZR]";
    }

    std::ostringstream out;
    for(const auto& l : L)
        out << l << '\n';
    res.text = out.str();
    return res;
}
} // namespace FrescoGen

// ============================================================================= the macro
void MakeFrescoInputs()
{
    using namespace FrescoGen;

    // ---------------- settings you may want to change ----------------
    std::string templatePath {"7Lidp8Li_prior.in"};
    std::string outDir {"fresco_scan"};
    std::vector<double> exList {2.255, 2.83, 3.00, 3.17, 3.91, 4.57, 5.45, 5.94, 6.53, 7.80, 8.63};
    std::vector<Orbital> orbitals {{"p32", 1, 1.5}, {"d52", 2, 2.5}, {"p12", 1, 0.5}, {"d32", 2, 1.5}, {"f72", 3, 3.5}}; // add p12, d32, ... here later
    std::vector<double> finalJ {1, 2,
        3, 4};      // J of the 8Li states to simulate (2, 3, 4 ...); parity from the orbital: p -> J+, d -> J-
    Settings st; // Q0, Sn, shiftEr
    // st.shiftEr = true;  // also move er with be (see notes)

    // transfer model: TransferModel::FiniteRange (template as it is) or TransferModel::ZeroRange (ZR-LEA).
    // The results go to <outDir>/FR or <outDir>/ZR, so both models can be kept side by side.
    st.model = TransferModel::FiniteRange;
    // st.model = TransferModel::ZeroRange;
    // st.zrRmatch = 200.; st.zrRsp = 200.;   // ZR only (these are the defaults)

    // depth (p1 of kp=3, type=1) taken from the output table of search_depths()
    std::string depthPath {"resultados_profundidad.txt"};
    st.setDepth = true;                     // false: p1 stays as in the template
    st.criterion = DepthCriterion::Cross90; // DepthCriterion::Inflexion or DepthCriterion::Cross90
    st.branch = 1;                          // "rama" column: 1 = shallowest solution
    st.extrap = Extrapolation::Linear;      // outside the Ex range of the table: Linear or Clamp
    // st.maxDeltaE = 0.05;                       // MeV, warning if |E_res - E_obj| of a used point is larger

    // bin size (er of the overlap) from Gamma of the same table: er = factor x Gamma
    st.binFromGamma = true; // false: er stays as in the template (or shiftEr)
    // st.binTiers = {{1e-2, 30.}, {1e-1, 10.}, {1., 6.}};  // Gamma < limit (MeV) -> factor
    // st.binFactorLarge = 3.;                    // factor if Gamma is above the last limit
    // st.erSign = 0;                             // 0: sign of er in the template; +1 / -1: force it

    // external adiabatic potential and execution of FRESCO
    std::string fort4Path {"fort.4"}; // external adiabatic potential, copied into every folder
    bool copyFort4 = true;
    bool runFresco = true; // after writing everything: fresco < fresco.in > fresco.out in each folder
    std::string frescoExe {"fresco"};
    int nJobs = 6;        // inputs run at the same time (1 = one by one)
    bool cleanOld = true; // delete the previous fresco.in/out/err and fort.N (not fort.4) of each folder first

    // ---------------- reaction (same as GetOMPsParameters) ----------------
    int Z = 3;
    int A_dd = 7;
    int A_dp = A_dd + 1;
    double energy = 7.26557; // 7Li beam time

    std::string beam = "7Li";
    std::string target = "d";
    std::string light = "p";
    std::string heavy = "8Li";
    ActPhysics::Particle pb {beam};
    ActPhysics::Particle pt {target};
    ActPhysics::Particle pl {light};
    ActPhysics::Particle ph {heavy};

    // ---------------- template ----------------
    std::vector<std::string> tpl;
    {
        std::ifstream f(templatePath);
        if(!f)
        {
            std::cerr << "Cannot open template " << templatePath << std::endl;
            return;
        }
        std::string line;
        while(std::getline(f, line))
        {
            if(!line.empty() && line.back() == '\r')
                line.pop_back();
            tpl.push_back(line);
        }
    }

    if(copyFort4 && !std::filesystem::exists(fort4Path))
    {
        std::cerr << "Cannot find " << fort4Path << " (external adiabatic potential)" << std::endl;
        return;
    }

    // ---------------- depth table ----------------
    DepthTable depths;
    const bool useTable {st.setDepth || st.binFromGamma};
    if(useTable)
    {
        try
        {
            auto n = depths.Read(depthPath);
            std::cout << "Depth table " << depthPath << ": " << n
                      << " points, criterion = " << CriterionName(st.criterion) << ", branch = " << st.branch
                      << std::endl;
        }
        catch(const std::exception& e)
        {
            std::cerr << e.what() << std::endl;
            return;
        }
    }

    const std::string modelDir {outDir + "/" + ModelName(st.model)}; // fresco_scan/FR or fresco_scan/ZR
    std::filesystem::create_directories(modelDir);
    std::ofstream manifest(modelDir + "/manifest.csv");
    manifest << "Ex,orbital,l,j,bandt,qval,be,equivalentEnergy,depth,gamma,er,model,J\n";

    std::cout << "Transfer model: "
              << (st.model == TransferModel::FiniteRange ? "finite range (FR)" : "zero range (ZR-LEA)") << std::endl;
    std::cout << "   Ex  J^pi  orb   l    j  bandt     qval       be   Eequiv     depth     Gamma        er"
              << std::endl;
    // (orbital, J) pairs to simulate; the J that cannot be built from 7Li(3/2) + orbital are skipped
    std::vector<std::pair<Orbital, double>> combos;
    for(const auto& orb : orbitals)
        for(double J : finalJ)
        {
            if(CanCouple(J, orb))
                combos.emplace_back(orb, J);
            else
                std::cout << "Skipped: J=" << Fmt(J, 1) << " cannot be built from 7Li(3/2) + " << orb.name << std::endl;
        }

    int nWritten {};
    std::vector<std::string> dirs; // folders with a written input, to run FRESCO on them
    for(double Ex : exList)
    {
        auto kin {ActPhysics::Kinematics(pt, pb, ph, pl, energy * 2, Ex)};
        double eq {kin.ComputeEquivalentBeamEnergy()};

        KDParams koningDelarocheRemanent(Z, A_dp - 1, eq); // remanent term: 7Li + p
        KDParams koningDelaroche(Z, A_dp, eq);             // p + 8Li
        OMPNumbers kd = koningDelaroche.Get();
        OMPNumbers rem = koningDelarocheRemanent.Get();

        for(const auto& [orb, J] : combos)
        {
            try
            {
                const auto dir =
                    modelDir + "/Ex_" + Fmt(Ex, 3) + "/" + StateLabel(J, FinalParity(orb)) + "/" + orb.name;
                if(cleanOld)
                    CleanFolder(dir); // before BuildInput: if it fails, no old input or output stays in the folder
                auto r = BuildInput(tpl, Ex, orb, J, kd, rem, st, useTable ? &depths : nullptr);
                std::filesystem::create_directories(dir);
                std::ofstream(dir + "/fresco.in") << r.text;
                if(copyFort4)
                    std::filesystem::copy_file(fort4Path, dir + "/fort.4",
                                               std::filesystem::copy_options::overwrite_existing);
                dirs.push_back(dir);
                manifest << Fmt(Ex, 3) << ',' << orb.name << ',' << orb.l << ',' << Fmt(orb.j, 1) << ',' << r.bandt
                         << ',' << Fmt(r.qval, 3) << ',' << Fmt(r.be, 3) << ',' << Fmt(eq, 5) << ','
                         << (r.depthSet ? Fmt(r.depth, 4) : std::string {}) << ','
                         << (r.binSet ? Fmt(r.gamma, 5) : std::string {}) << ','
                         << (r.binSet ? Fmt(r.er, 5) : std::string {}) << ',' << ModelName(st.model) << ',' << Fmt(J, 1)
                         << '\n';
                char buf[240];
                std::snprintf(buf, sizeof(buf), "%5.3f  %-4s %-4s %2d %4.1f  %+d  %9.3f %9.3f %8.4f %9s %9s %9s", Ex,
                              StateLabel(J, r.bandt).c_str(), orb.name.c_str(), orb.l, orb.j, r.bandt, r.qval, r.be, eq,
                              r.depthSet ? Fmt(r.depth, 3).c_str() : "---", r.binSet ? Fmt(r.gamma, 4).c_str() : "---",
                              r.binSet ? Fmt(r.er, 4).c_str() : "---");
                std::cout << buf;
                if(!r.depthInfo.empty())
                    std::cout << "   (" << r.depthInfo << ")";
                std::cout << std::endl;
                for(const auto& w : r.warns)
                    std::cout << "      WARNING: " << w << std::endl;
                nWritten++;
            }
            catch(const std::exception& e)
            {
                std::cerr << "!! Ex=" << Ex << " J=" << J << " " << orb.name << ": " << e.what() << std::endl;
            }
        }
    }
    std::cout << "Wrote " << nWritten << " inputs under " << modelDir << "/ (see manifest.csv)" << std::endl;

    if(runFresco && !dirs.empty())
    {
        std::cout << "Running " << frescoExe << " in " << dirs.size() << " folders (nJobs = " << nJobs << ")"
                  << std::endl;
        RunAll(dirs, frescoExe, nJobs);
    }
}