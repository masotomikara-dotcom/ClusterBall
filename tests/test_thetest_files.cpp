// Suite auditor: static checks, build/run of every tests/test_*.cpp, independent LJ/Velocity-Verlet oracle.
// Run from the project root. Options: --static-only, --endurance.
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <regex>
#include <string>
#include <vector>
#include "include/cal/calculator.hpp"
#include "include/core/dynamics.hpp"
#include "include/core/system.hpp"

namespace fs = std::filesystem;

namespace {
const std::string kSelf = "test_thetest_files.cpp";
constexpr size_t kBaselineTests = 20;
constexpr double kLooseTol = 1e-3;
constexpr double kEps = 0.996, kSig = 3.4, kMass = 39.9623831175, kN = 22, kRCut = 8.0, kSkin = 1.0;

struct Tally { int errors = 0, warnings = 0, passed = 0, buildFail = 0, runFail = 0, skipped = 0, oracleFail = 0; };

// Blanks comments and literals, preserving line numbers.
std::string strip(const std::string& s) {
    std::string out = s;
    const size_t n = s.size();
    for (size_t i = 0; i < n;) {
        size_t end = i;
        if (s.compare(i, 2, "//") == 0) end = std::min(s.find('\n', i), n);
        else if (s.compare(i, 2, "/*") == 0) {
            const size_t close = s.find("*/", i + 2);
            end = close == std::string::npos ? n : close + 2;
        } else if (s.compare(i, 2, "R\"") == 0 && s.find('(', i + 2) != std::string::npos) {
            const size_t open = s.find('(', i + 2);
            const std::string delim = ")" + s.substr(i + 2, open - i - 2) + "\"";
            const size_t close = s.find(delim, open + 1);
            end = close == std::string::npos ? n : close + delim.size();
        } else if (s[i] == '"' || (s[i] == '\'' && (i == 0 || !std::isalnum(static_cast<unsigned char>(s[i - 1]))))) {
            end = i + 1;
            while (end < n && s[end] != s[i] && s[end] != '\n') end += s[end] == '\\' ? 2 : 1;
            end = std::min(end + 1, n);
        }
        if (end == i) { ++i; continue; }
        for (; i < end; ++i) if (out[i] != '\n') out[i] = ' ';
    }
    return out;
}

std::vector<std::string> splitLines(const std::string& s) {
    std::vector<std::string> lines(1);
    for (char c : s) { if (c == '\n') lines.emplace_back(); else lines.back() += c; }
    return lines;
}

void report(Tally& t, bool error, const fs::path& file, size_t line, const std::string& rule, const std::string& text) {
    ++(error ? t.errors : t.warnings);
    std::cout << (error ? "ERROR " : "WARN  ") << file.string() << ':' << line << ' ' << rule << " | " << text << '\n';
}

bool canFail(const std::string& code) {
    static const std::regex abortive(R"(\b(assert|abort|terminate)\s*\(|\bthrow\b|\bexit\s*\((?!\s*(0|EXIT_SUCCESS)\s*\)))");
    static const std::regex mainHead(R"(\bint\s+main\s*\()");
    static const std::regex ret(R"(\breturn\b([^;]*);)");
    if (std::regex_search(code, abortive)) return true;
    std::smatch head;
    if (!std::regex_search(code, head, mainHead)) return false;
    const size_t open = code.find('{', head.position());
    if (open == std::string::npos) return false;
    size_t close = open;
    for (int depth = 0; close < code.size(); ++close) {
        if (code[close] == '{') ++depth;
        if (code[close] == '}' && --depth == 0) break;
    }
    const std::string body = code.substr(open, close - open);
    for (std::sregex_iterator it(body.begin(), body.end(), ret), last; it != last; ++it) {
        std::string expr = (*it)[1].str();
        expr.erase(std::remove_if(expr.begin(), expr.end(), [](unsigned char c) { return std::isspace(c); }), expr.end());
        if (expr != "0" && expr != "EXIT_SUCCESS") return true;
    }
    return false;
}

// Only rules the compiler cannot enforce. "audit:allow" on a line waives it.
void auditSource(const fs::path& file, Tally& t) {
    std::ifstream in(file, std::ios::binary);
    if (!in) { report(t, true, file, 0, "UNREADABLE", "cannot open"); return; }
    const std::string raw((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    const std::string code = strip(raw);
    const std::string mutators = R"(\s*\.\s*\w+\s*\.\s*(push_back|emplace_back|pop_back|insert|emplace|erase|resize|clear|assign|swap)\b)";
    std::vector<std::regex> soa{std::regex(R"(\bdata\(\))" + mutators), std::regex(R"(\bstd::(sort|stable_sort|reverse|shuffle|rotate)\s*\([^;]*\bdata\(\)\s*\.)")};
    const std::regex alias(R"(\bAtomData\s*&\s*(\w+)|\bauto\s*&\s*(\w+)\s*=[^;]*\bdata\(\)\s*;)");
    for (std::sregex_iterator it(code.begin(), code.end(), alias), last; it != last; ++it) {
        const std::string name = (*it)[1].matched ? (*it)[1].str() : (*it)[2].str();
        soa.emplace_back("\\b" + name + mutators);
    }
    static const std::regex exact(R"([=!]=\s*-?(\d+\.\d*|\.\d+|\d+[eE]-?\d+)|(\d+\.\d*|\.\d+)\s*[=!]=)");
    static const std::regex namedTol(R"(\b\w*(?:tol|Tol|TOL)\w*\s*[={]\s*(\d*\.?\d+(?:[eE][-+]?\d+)?))");
    static const std::regex inlineTol(R"(\babs\s*\(.*\)\s*<=?\s*(\d*\.?\d+(?:[eE][-+]?\d+)?))");
    static const std::regex include(R"(^\s*#\s*include\s*"([^"]+)\")");
    const std::vector<std::string> rawLines = splitLines(raw), codeLines = splitLines(code);
    for (size_t i = 0; i < codeLines.size(); ++i) {
        const std::string& line = codeLines[i];
        const std::string& original = rawLines[i];
        if (original.find("audit:allow") != std::string::npos) continue;
        std::smatch m;
        for (const std::regex& rule : soa) if (std::regex_search(line, rule)) { report(t, true, file, i + 1, "SOA_MUTATION", original); break; }
        if (std::regex_search(line, exact)) report(t, false, file, i + 1, "FLOAT_EXACT", original);
        for (const std::regex* rule : {&namedTol, &inlineTol})
            if (std::regex_search(line, m, *rule) && std::strtod(m[1].str().c_str(), nullptr) > kLooseTol) report(t, false, file, i + 1, "LOOSE_TOL", original);
        if (std::regex_search(original, m, include) && m[1].str().rfind("include/", 0) != 0 && m[1].str().rfind("tests/", 0) != 0) report(t, false, file, i + 1, "INCLUDE_PATH", original);
        if (std::any_of(original.begin(), original.end(), [](char c) { return static_cast<unsigned char>(c) > 127; })) report(t, false, file, i + 1, "NON_ASCII", original);
    }
    if (!canFail(code)) report(t, true, file, 0, "CANNOT_FAIL", "no main() or no nonzero exit path");
}

std::string quote(const fs::path& p) { return "'" + p.string() + "'"; }

bool shell(const std::string& command) {
    std::cout.flush();
    return std::system(command.c_str()) == 0;
}

std::vector<fs::path> sources(const fs::path& dir) {
    std::vector<fs::path> out;
    if (fs::is_directory(dir))
        for (const auto& e : fs::directory_iterator(dir)) if (e.path().extension() == ".cpp") out.push_back(e.path());
    std::sort(out.begin(), out.end());
    return out;
}

// The compiler is the API-contract check; each test's exit code is its physics verdict.
void buildAndRun(const std::vector<fs::path>& tests, bool endurance, Tally& t) {
    const char* home = std::getenv("HOME");
    if (!home) { ++t.errors; std::cout << "ERROR HOME is not set\n"; return; }
    const char* cxxEnv = std::getenv("CXX");
    const std::string cxx = std::string(cxxEnv ? cxxEnv : "g++") + " -std=c++17 -O2 -I. -pthread ";
    const fs::path out = fs::path(home) / "clusterball-build" / "audit";
    fs::remove_all(out);
    fs::create_directories(out);
    std::string objects;
    int index = 0;
    for (const char* dir : {"src/core", "src/cal", "tests/builders"}) {
        for (const fs::path& src : sources(dir)) {
            const fs::path obj = out / (std::to_string(index++) + "_" + src.stem().string() + ".o");
            if (!shell(cxx + "-c " + quote(src) + " -o " + quote(obj))) { ++t.buildFail; std::cout << "BUILD_FAIL " << src.string() << '\n'; continue; }
            objects += " " + quote(obj);
        }
    }
    const fs::path lib = out / "libaudit.a";
    if (objects.empty() || !shell("ar rcs " + quote(lib) + objects)) { ++t.buildFail; std::cout << "BUILD_FAIL library\n"; return; }
    for (const fs::path& test : tests) {
        const std::string name = test.stem().string();
        const bool isEndurance = name.find("endurance") != std::string::npos;
        if (isEndurance && !endurance) { ++t.skipped; std::cout << "SKIP       " << name << " (use --endurance)\n"; continue; }
        const fs::path binary = out / name;
        if (!shell(cxx + quote(test) + " " + quote(lib) + " -o " + quote(binary))) { ++t.buildFail; std::cout << "BUILD_FAIL " << name << '\n'; continue; }
        if (!shell((isEndurance ? "" : "timeout 600 ") + quote(binary))) { ++t.runFail; std::cout << "RUN_FAIL   " << name << '\n'; continue; }
        ++t.passed;
        std::cout << "PASS       " << name << '\n';
    }
}

double refU(double r) {
    const double s6 = std::pow(kSig / r, 6);
    return 4.0 * kEps * (s6 * s6 - s6);
}

double refF(double r) {
    const double s6 = std::pow(kSig / r, 6);
    return 24.0 * kEps / r * (2.0 * s6 * s6 - s6);
}

void check(const std::string& name, bool apiOk, double got, double want, double tol, Tally& t) {
    const double absErr = std::abs(got - want);
    const bool ok = apiOk && absErr <= tol;
    t.oracleFail += !ok;
    std::cout << (ok ? "PASS " : "FAIL ") << name << " got=" << got << " want=" << want << " abs=" << absErr << " rel=" << (want != 0.0 ? absErr / std::abs(want) : 0.0) << " tol=" << tol << (apiOk ? "" : " api=false") << '\n';
}

cb::System pairSystem(double r) {
    const std::vector<cb::Atom> atoms{cb::Atom(1, 18, kN, cb::Vec3{0.0, 0.0, 0.0}), cb::Atom(2, 18, kN, cb::Vec3{r, 0.0, 0.0})};
    return cb::System(atoms);
}

// Expected values come from the handover equations, never from the library. Assumes the default Boundary is non-periodic.
void oracle(Tally& t) {
    std::cout.precision(12);
    for (double r : {3.2, 3.4, std::pow(2.0, 1.0 / 6.0) * kSig, 5.0, kRCut - 0.01, kRCut + 0.01}) {
        cb::System system = pairSystem(r);
        cb::Calculator calculator(kEps, kSig, kRCut, kSkin);
        double energy = 0.0;
        const bool ok = calculator.calculate(system, &energy);
        check("pair energy r=" + std::to_string(r), ok, energy, r < kRCut ? refU(r) : 0.0, 1e-12, t);
    }
    std::vector<cb::Atom> atoms;
    std::vector<cb::Vec3> pos;
    for (int i = 0; i < 27; ++i) {
        const double id = i + 1.0;
        pos.push_back({3.8 * (i % 3) + 0.15 * std::sin(id), 3.8 * (i / 3 % 3) + 0.15 * std::sin(2.0 * id), 3.8 * (i / 9) + 0.15 * std::sin(3.0 * id)});
        atoms.emplace_back(i + 1, 18, kN, pos.back());
    }
    double expected = 0.0;
    int pairs = 0;
    for (size_t i = 0; i < pos.size(); ++i) {
        for (size_t j = i + 1; j < pos.size(); ++j) {
            const double r = std::hypot(pos[i].x - pos[j].x, pos[i].y - pos[j].y, pos[i].z - pos[j].z);
            if (r < kRCut) { expected += refU(r); ++pairs; }
        }
    }
    cb::System cluster(atoms);
    cb::Calculator clusterCalculator(kEps, kSig, kRCut, kSkin);
    double energy = 0.0;
    const bool clusterOk = clusterCalculator.calculate(cluster, &energy);
    check("cluster energy pairs=" + std::to_string(pairs), clusterOk, energy, expected, 1e-10, t);
    // One Velocity-Verlet step from rest: PE fixes force sign, KE fixes magnitude and unit factors.
    const double r0 = 3.5;
    {
        const double dt = 0.01;
        const double r1 = r0 + 100.0 * refF(r0) * dt * dt / kMass;
        const double ke1 = 25.0 * std::pow(refF(r0) + refF(r1), 2) * dt * dt / kMass;
        cb::System system = pairSystem(r0);
        cb::Calculator calculator(kEps, kSig, kRCut, kSkin);
        cb::Dynamics dynamics(calculator);
        double pe = 0.0, ke = 0.0;
        const bool ok = dynamics.initialize(system, &pe, &ke) && dynamics.step(system, dt, &pe, &ke);
        check("one step potential", ok, pe, refU(r1), 1e-10, t);
        check("one step kinetic", ok, ke, ke1, 1e-9 * ke1, t);
    }
    cb::System system = pairSystem(r0);
    cb::Calculator calculator(kEps, kSig, kRCut, kSkin);
    cb::Dynamics dynamics(calculator);
    double pe = 0.0, ke = 0.0, maxDrift = 0.0;
    bool ok = dynamics.initialize(system, &pe, &ke);
    const int steps = 2000;
    for (int i = 0; ok && i < steps; ++i) {
        ok = dynamics.step(system, 0.001, &pe, &ke);
        const double drift = std::abs(pe + ke - refU(r0));
        if (!(drift <= maxDrift)) maxDrift = drift;
    }
    check("NVE max energy error steps=" + std::to_string(steps), ok, maxDrift, 0.0, 1e-4, t);
}
}

int main(int argc, char** argv) {
    bool staticOnly = false, endurance = false;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--static-only") staticOnly = true;
        else if (arg == "--endurance") endurance = true;
        else { std::cout << "unknown option " << arg << '\n'; return 2; }
    }
    if (!fs::is_directory("tests") || !fs::is_directory("src")) { std::cout << "run from the project root\n"; return 2; }
    std::vector<fs::path> tests;
    for (const fs::path& p : sources("tests"))
        if (p.filename().string().rfind("test_", 0) == 0 && p.filename() != kSelf) tests.push_back(p);
    Tally t;
    if (tests.empty()) report(t, true, "tests", 0, "NO_TESTS", "nothing to audit");
    else if (tests.size() < kBaselineTests) report(t, false, "tests", 0, "TEST_COUNT", std::to_string(tests.size()) + " < baseline " + std::to_string(kBaselineTests));
    std::cout << "== static ==\n";
    for (const fs::path& test : tests) auditSource(test, t);
    if (!staticOnly) {
        std::cout << "== build/run ==\n";
        buildAndRun(tests, endurance, t);
    }
    std::cout << "== oracle ==\n";
    oracle(t);
    std::cout << "files=" << tests.size() << " errors=" << t.errors << " warnings=" << t.warnings << " pass=" << t.passed << " build_fail=" << t.buildFail << " run_fail=" << t.runFail << " skipped=" << t.skipped << " oracle_fail=" << t.oracleFail << '\n';
    return t.errors || t.buildFail || t.runFail || t.oracleFail ? 1 : 0;
}
