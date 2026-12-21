#pragma once
#include <vector>
#include <string>
enum class SlopeStart { Zero, Minmod, VanLeer, ThirdOrder };
enum class SlopeMode  { Sequential, Simultaneous };
struct SemenovSlopes { std::vector<double> s; int passes = 0; };
SemenovSlopes semenov_slopes(const std::vector<double>& u,
                             SlopeStart start, SlopeMode mode, bool periodic);
SlopeStart parse_slope_start(const std::string& s);
SlopeMode  parse_slope_mode(const std::string& s);
std::vector<double> initial_slopes_pub(const std::vector<double>& u,SlopeStart st,bool periodic);
void check_semenov_limit();