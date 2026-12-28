// usage: drv2 STAT SPLIT PERM MAXSEC JOIN < "r c" rows ; PERM "-" or "2,0,1,..."; SPLIT = split_option (+16: flip)
#include <chrono>
#include <cstdio>
#include <iostream>
#include <sstream>
#include <cstdlib>
#include "exactcounts/rxc.hpp"
using namespace exactcounts;
int main(int argc, char** argv) {
  detail_rxc::max_transitions = 1500000000; detail_rxc::kMaxNodeBytes = 4e10; detail_rxc::kMaxEntries = 6e9;
  std::string stat = argv[1]; { int f = atoi(argv[2]); detail_rxc::flip_option = (f >> 4) & 1; detail_rxc::split_option = f & 15; }
  std::string perm = argv[3]; double maxsec = atof(argv[4]); detail_rxc::join_at = atoi(argv[5]); if (argc > 6) detail_rxc::cut_mask = atoi(argv[6]); if (argc > 7) detail_rxc::cut_h = atoi(argv[7]); if (argc > 8) detail_rxc::compose_mask = atoi(argv[8]); if (argc > 9) detail_rxc::step_rule = atoi(argv[9]); if (getenv("EST_LOG")) detail_rxc::est_log = 1; if (getenv("COUNT_MODE")) detail_rxc::count_mode = 1;
  if (getenv("RADIX")) detail_rxc::radix_mode = 1;
  if (getenv("FUSE")) detail_rxc::fuse_mode = 1; if (getenv("EST_BUDGET")) detail_rxc::est_budget_knob = atof(getenv("EST_BUDGET"));
  if (perm != "-") { std::stringstream ss(perm); std::string t; while (std::getline(ss, t, ',')) detail_rxc::col_perm.push_back(std::stoi(t)); }
  int r, c; std::cin >> r >> c; std::vector<std::vector<int>> t(r, std::vector<int>(c));
  long long tot = 0; for (auto& row : t) for (auto& v : row) { std::cin >> v; tot += v; }
  detail_rxc::Net P; double st = 0;
  detail_rxc::setup_net(t, detail_rxc::table_stat(stat), 1, tot, P, st);
  if (getenv("EPS_SCALE")) P.eps *= atof(getenv("EPS_SCALE")); P.maxsec = maxsec; auto t0 = std::chrono::steady_clock::now(); P.t0 = t0;
  double p = -1; std::string status = "ok";
  try { p = P.solve(); } catch (std::exception& e) { status = e.what(); }
  double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  long long nodes = 0; for (auto& s : P.S) nodes += s.size();
  std::printf("{\"eps\":%.6g,\"status\":\"%s\",\"p\":%.15g,\"t\":%.4g,\"tdisc\":%.4g,\"tcomp\":%.4g,\"ncomp\":%d,\"work\":%lld,\"ntrans\":%zu,\"nodes\":%lld,\"r\":%d,\"c\":%d,\"C\":[",
              P.eps, status.c_str(), p, sec, P.tdisc, P.tcompose, P.ncomposed, P.work, P.ntrans, nodes, P.r, P.c);
  for (int j = 0; j < P.c; ++j) std::printf("%s%d", j ? "," : "", P.C[j]);
  std::printf("],\"R\":[");
  for (int i = 0; i < P.r; ++i) std::printf("%s%d", i ? "," : "", P.R[i]);
  std::printf("],\"disc\":[");
  for (size_t k = 0; k < P.disclog.size(); ++k) std::printf("%s[%d,%zu]", k ? "," : "", P.disclog[k].first, P.disclog[k].second);
  std::printf("],\"steps\":[");
  for (size_t k = 0; k < P.steplog.size(); ++k) { auto& z = P.steplog[k]; std::printf("%s[\"%c\",%d,%.0f,%.0f,%.4g,%.6g]", k ? "," : "", z.dir, z.stage, z.entries, z.work, z.sec, z.mass); }
  std::printf("],\"prof\":[%.4g,%.4g,%.4g,%.4g,%.4g,%.4g]}\n", detail_rxc::prof_add, detail_rxc::prof_copy, detail_rxc::prof_sort, detail_rxc::prof_suf, detail_rxc::prof_join, detail_rxc::prof_fjoin);
}
