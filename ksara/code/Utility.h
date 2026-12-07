#ifndef _UTILITY_H_
#define _UTILITY_H_

#include <ctime>
#include <cstdlib>
#include <cstdio>
#include <cmath>
#include <cstring>
#include <string>
#include <vector>
#include <algorithm>
#include <sstream>
#include <iostream>
#include <queue>
#include <set>
#include <csignal>


#include <cassert>

using ui = unsigned int; // vertex type
using ept = unsigned long; // edge pointer type; unsigned int can be used to process upto two billion undirected edges

// The async signal handler may only store a sig_atomic_t value.  Solver code
// observes the request at its normal timeout polling points and then exits via
// the regular result-reporting path.
extern volatile std::sig_atomic_t g_stop_signal;

inline bool stop_requested() {
	return g_stop_signal != 0;
}

void publish_signal_best_size(ui best_size);
void register_signal_checkpoint_file(const std::string &path);
void close_signal_checkpoint_file();
void write_signal_checkpoint(int signal_number);

#define pb push_back
#define mp make_pair

class Utility {
public:
	static FILE *open_file(const char *file_name, const char *mode) {
		FILE *f = fopen(file_name, mode);
		if(f == nullptr) {
			printf("Can not open file: %s\n", file_name);
			exit(1);
		}

		return f;
	}

	static std::string integer_to_string(long long number) {
		std::vector<ui> sequence;
		if(number == 0) sequence.pb(0);
		while(number > 0) {
			sequence.pb(number%1000);
			number /= 1000;
		}

		char buf[5];
		std::string res;
		for(ui i = sequence.size();i > 0;i --) {
			if(i == sequence.size()) sprintf(buf, "%u", sequence[i-1]);
			else sprintf(buf, ",%03u", sequence[i-1]);
			res += std::string(buf);
		}
		return res;
	}
};

#endif
