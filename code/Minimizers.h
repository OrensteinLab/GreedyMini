#pragma once

#include <string>
#include "config.h"

bool parse_arguments(int argc, char* argv[], Config& config);
void print_usage(const char* prog_name);

void run_create(Config& config);
void run_improve(Config& config);
void run_measure(Config& config);
void run_extend_k(Config& config);
void run_export(Config& config);
void run_interactive_menu(Config& config);
