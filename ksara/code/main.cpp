#include "Graph.h"
#include "Utility.h"
#include "Timer.h"
#include "popl.hpp"
#include <cstdio>
#include <cmath>
#include <csignal>
#include <fcntl.h>
#include <iostream>
#include <unistd.h>

#define _GLOBAL_TIME_LIMIT (3600.0)

using namespace std;
using namespace popl;

volatile std::sig_atomic_t g_stop_signal = 0;

namespace {

volatile std::sig_atomic_t g_signal_best_size = 0;
volatile std::sig_atomic_t g_signal_checkpoint_fd = -1;

void append_literal(char *buffer, size_t &position, const char *text) {
    while(*text != '\0') buffer[position++] = *text++;
}

void append_unsigned(char *buffer, size_t &position, unsigned int value) {
    char digits[16];
    size_t count = 0;
    do {
        digits[count++] = static_cast<char>('0' + value % 10U);
        value /= 10U;
    } while(value != 0U);
    while(count > 0) buffer[position++] = digits[--count];
}

} // namespace

void publish_signal_best_size(ui best_size) {
    const std::sig_atomic_t snapshot = static_cast<std::sig_atomic_t>(best_size);
    if(snapshot > g_signal_best_size) g_signal_best_size = snapshot;
}

void register_signal_checkpoint_file(const std::string &path) {
    close_signal_checkpoint_file();
    g_signal_checkpoint_fd = open(path.c_str(), O_WRONLY | O_APPEND | O_CLOEXEC);
}

void close_signal_checkpoint_file() {
    const int fd = static_cast<int>(g_signal_checkpoint_fd);
    g_signal_checkpoint_fd = -1;
    if(fd >= 0) close(fd);
}

void write_signal_checkpoint(int signal_number) {
    g_stop_signal = signal_number;

    char buffer[192];
    size_t position = 0;
    append_literal(buffer, position, "\nemergency interrupted: 1\ntermination signal: ");
    append_unsigned(buffer, position, static_cast<unsigned int>(signal_number));
    append_literal(buffer, position, "\nemergency best size: ");
    append_unsigned(buffer, position, static_cast<unsigned int>(g_signal_best_size));
    append_literal(buffer, position, "\nemergency exact: 0\n");

    // write() is async-signal-safe.  A short write is still useful as an
    // emergency marker; normal cooperative shutdown emits the canonical final
    // record afterwards.
    const ssize_t stderr_written = write(STDERR_FILENO, buffer, position);
    (void)stderr_written;
    const int fd = static_cast<int>(g_signal_checkpoint_fd);
    if(fd >= 0 && fd != STDERR_FILENO) {
        const ssize_t checkpoint_written = write(fd, buffer, position);
        (void)checkpoint_written;
    }
}

namespace {

void handle_stop_signal(int signal_number) {
    write_signal_checkpoint(signal_number);
}

void install_stop_signal_handlers() {
    struct sigaction action;
    std::memset(&action, 0, sizeof(action));
    action.sa_handler = handle_stop_signal;
    sigemptyset(&action.sa_mask);
    sigaddset(&action.sa_mask, SIGTERM);
    sigaddset(&action.sa_mask, SIGINT);
    action.sa_flags = SA_RESTART;
    sigaction(SIGTERM, &action, nullptr);
    sigaction(SIGINT, &action, nullptr);
}

} // namespace

int main(int argc, char *argv[]){
    install_stop_signal_handlers();
    setvbuf(stdout, nullptr, _IOLBF, 0);
    setvbuf(stderr, nullptr, _IONBF, 0);
    std::cout.setf(std::ios::unitbuf);

    OptionParser op("Allowed options");
    auto k_option = op.add<Value<int>>("k", "k", "\'the value of k for k-plex\'");
    auto time_limit_option = op.add<Value<double>>("t", "time", "\'time limit in seconds\'");
    auto graph_option = op.add<Value<string>>("g", "graph", "\'path to input graph file\'");
    auto output_dir_option = op.add<Value<string>>("d", "dir", "\'path to output graph file directory\'");
    auto lb_option = op.add<Value<string>>("l", "lb", "\'lower-bound method: old or new\'");
    auto reduction_option = op.add<Value<string>>("r", "reduction", "\'reduction method: none, drm, mrm, or hmrm\'");
    auto mode_option = op.add<Value<string>>("m", "mode", "\'run mode: preprocess or exact\'");
    auto mrm_cache_budget_option = op.add<Value<double>>("", "mrm-cache-budget-gb", "\'MRM reverse-cache budget in GiB; 0 means unlimited\'");
    auto kdn_matrix_budget_option = op.add<Value<double>>("", "kdn-budget-gb", "\'dense kDN matrix budget in GiB; 0 means unlimited\'");
    auto lb_budget_option = op.add<Value<double>>("", "lb-budget-seconds", "SALB extension budget in seconds; omitted means no separate cap, 0 means BaseLB only");
    auto lb_cache_budget_option = op.add<Value<double>>("", "lb-cache-budget-gb", "LB neighborhood-cache budget in GiB for odd k>=5; default 80, 0 means unlimited");
    auto salb_seed_limit_option = op.add<Value<int>>("", "salb-seed-limit", "Maximum SALB starting edges for odd k; default 4096");
    auto forced_closure_option = op.add<Value<string>>("", "forced-closure", "dense BnB forced-neighborhood closure: on or off");
    auto conflict_bound_option = op.add<Value<string>>("", "conflict-bound", "dense BnB conflict matching bound: on or off");
    auto branch_rule_option = op.add<Value<string>>("", "branch-rule", "dense BnB branch rule: min-kdegree or reduction-aware");
    auto conflict_gap_option = op.add<Value<int>>("", "conflict-gap-threshold", "maximum incumbent gap for the conflict matching bound");
    auto conflict_scan_budget_option = op.add<Value<long long>>("", "conflict-scan-budget", "maximum pair checks per matching-bound call; 0 means unlimited");
    auto branch_sample_option = op.add<Value<int>>("", "branch-sample-size", "number of low-k-degree candidates scored by reduction-aware branching");
    auto output_solution_option = op.add<Switch>("", "output-solution", "\'write lower-bound and final solution vertices to the result file\'");
    op.parse(argc, argv);
    if(!graph_option->is_set()) {
		printf("!!! Path to input graph file is not provided! Exit !!!\n");
		return 0;
	}
    if(!k_option->is_set()) {
		printf("!!! k value is not provided! Exit !!!\n");
		return 0;
	}
    if(k_option->value() == 1) {
        printf("For the special case of computing maximum clique, please invoke SOTA maximum clique solver!\n");
        return 0;
    }
    if(k_option->value() <= 0) {
        printf("!!! k must be positive! Exit !!!\n");
        return 0;
    }
    string output_dir = "result";
    string lb_method = "new";
    string reduction_method = "mrm";
    string mode = "preprocess";
    double time_limit = _GLOBAL_TIME_LIMIT;
    double mrm_cache_budget_gb = 90.0;
    double kdn_matrix_budget_gb = 70.0;
    double lb_budget_seconds = -1.0;
    double lb_cache_budget_gb = 80.0;
    int salb_seed_limit = 4096;
    string forced_closure = "off";
    string conflict_bound = "off";
    string branch_rule = "min-kdegree";
    int conflict_gap_threshold = 64;
    long long conflict_scan_budget = 200000;
    int branch_sample_size = 16;
	if(output_dir_option->is_set()) output_dir = output_dir_option->value();
    if(lb_option->is_set()) lb_method = lb_option->value();
    if(reduction_option->is_set()) reduction_method = reduction_option->value();
    if(mode_option->is_set()) mode = mode_option->value();
    if(time_limit_option->is_set()) time_limit = time_limit_option->value();
    if(mrm_cache_budget_option->is_set()) mrm_cache_budget_gb = mrm_cache_budget_option->value();
    if(kdn_matrix_budget_option->is_set()) kdn_matrix_budget_gb = kdn_matrix_budget_option->value();
    if(lb_budget_option->is_set()) lb_budget_seconds = lb_budget_option->value();
    if(lb_cache_budget_option->is_set()) lb_cache_budget_gb = lb_cache_budget_option->value();
    if(salb_seed_limit_option->is_set()) salb_seed_limit = salb_seed_limit_option->value();
    if(forced_closure_option->is_set()) forced_closure = forced_closure_option->value();
    if(conflict_bound_option->is_set()) conflict_bound = conflict_bound_option->value();
    if(branch_rule_option->is_set()) branch_rule = branch_rule_option->value();
    if(conflict_gap_option->is_set()) conflict_gap_threshold = conflict_gap_option->value();
    if(conflict_scan_budget_option->is_set()) conflict_scan_budget = conflict_scan_budget_option->value();
    if(branch_sample_option->is_set()) branch_sample_size = branch_sample_option->value();
    if(lb_method != "old" && lb_method != "new") {
        printf("!!! lb must be old or new! Exit !!!\n");
        return 0;
    }
    if(reduction_method != "none" && reduction_method != "drm"
            && reduction_method != "mrm" && reduction_method != "hmrm") {
        printf("!!! reduction must be none, drm, mrm, or hmrm! Exit !!!\n");
        return 0;
    }
    if(mode != "preprocess" && mode != "exact") {
        printf("!!! mode must be preprocess or exact! Exit !!!\n");
        return 0;
    }
    if(mrm_cache_budget_gb < 0.0) {
        printf("!!! mrm-cache-budget-gb must be non-negative! Exit !!!\n");
        return 0;
    }
    if(kdn_matrix_budget_gb < 0.0) {
        printf("!!! kdn-budget-gb must be non-negative! Exit !!!\n");
        return 0;
    }
    if(lb_budget_seconds < 0.0 && lb_budget_option->is_set()) {
        printf("!!! lb-budget-seconds must be non-negative! Exit !!!\n");
        return 0;
    }
    if(!std::isfinite(lb_cache_budget_gb) || lb_cache_budget_gb < 0.0) {
        fprintf(stderr, "lb-cache-budget-gb must be finite and non-negative\n");
        return 2;
    }
    if(salb_seed_limit <= 0) {
        fprintf(stderr, "salb-seed-limit must be positive\n");
        return 2;
    }
    if(forced_closure != "on" && forced_closure != "off") {
        printf("!!! forced-closure must be on or off! Exit !!!\n");
        return 0;
    }
    if(conflict_bound != "on" && conflict_bound != "off") {
        printf("!!! conflict-bound must be on or off! Exit !!!\n");
        return 0;
    }
    if(branch_rule != "min-kdegree" && branch_rule != "reduction-aware") {
        printf("!!! branch-rule must be min-kdegree or reduction-aware! Exit !!!\n");
        return 0;
    }
    if(conflict_gap_threshold < 0) {
        printf("!!! conflict-gap-threshold must be non-negative! Exit !!!\n");
        return 0;
    }
    if(conflict_scan_budget < 0) {
        printf("!!! conflict-scan-budget must be non-negative! Exit !!!\n");
        return 0;
    }
    if(branch_sample_size <= 0) {
        printf("!!! branch-sample-size must be positive! Exit !!!\n");
        return 0;
    }
    BnbOptions bnb_options;
    bnb_options.forced_closure = forced_closure == "on";
    bnb_options.conflict_bound = conflict_bound == "on";
    bnb_options.branch_rule = branch_rule == "reduction-aware"
            ? BnbOptions::REDUCTION_AWARE : BnbOptions::MIN_KDEGREE;
    bnb_options.conflict_gap_threshold = static_cast<ui>(conflict_gap_threshold);
    bnb_options.conflict_scan_budget =
            static_cast<std::uint64_t>(conflict_scan_budget);
    bnb_options.branch_sample_size = static_cast<ui>(branch_sample_size);
    Graph *instance = new Graph(graph_option->value().c_str(), k_option->value(),time_limit,output_dir);
    instance->set_mrm_cache_budget_gb(mrm_cache_budget_gb);
    instance->set_kdn_matrix_budget_gb(kdn_matrix_budget_gb);
    instance->set_lb_budget_seconds(lb_budget_seconds);
    instance->set_lb_cache_budget_gb(lb_cache_budget_gb);
    instance->set_salb_seed_limit(static_cast<ui>(salb_seed_limit));
    instance->set_bnb_options(bnb_options);
    instance->initialization();
    //instance->debug();
    //ui LB =instance->k2_base_LB();
    // instance->init_kedge();
    // instance->kclub_exact();
    // instance->explore_k_neighbor();
    // instance->init_solution();
    // instance->IDROP_base_LB();
    // instance->preprocess();
    // instance->print_solution();
    // instance->kclique_DROP();
    //instance->DRM(LB);
    //instance->new_DRM(LB);
    // instance->odd_k_LB();
    // instance->new_odd_k_LB();
    //instance->preprocess();
    //instance->shrink_graph();
    //instance->test_shrink_graph();
    instance->pp(lb_method, reduction_method, mode, output_solution_option->is_set());
    delete instance;
    return 0;
}
