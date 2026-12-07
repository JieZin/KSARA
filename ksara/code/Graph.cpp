#include "Graph.h"
#include "Bnb_Solver.h"
#include "Sparse_Outer_Solver.h"
#include <sys/stat.h>
#include <algorithm>
#include <limits>
#include <new>

using namespace std;

Graph::Graph(const char *_dir, const int _K, const double _time_limit_seconds, const std::string &_output_dir) {
    dir = string(_dir);
    output_dir = _output_dir;
    K = _K;
    time_limit_seconds = _time_limit_seconds;
    n = m = 0;

    pstart = nullptr;
    pend  = nullptr;

    edges = nullptr;

    degree = nullptr;
    kdegree = nullptr;

    visit_stamp = nullptr;
    visit_epoch = 0;
    que = nullptr;
    ids = nullptr;
    rid = nullptr;
    ids_n = 0;

    deleted = nullptr;

    best_solution_size = 0;
    best_solution = nullptr;

    degeneracy = nullptr;
    degeneracy_order = nullptr;
    degeneracy_order_pos = nullptr; 
    s_heap = nullptr;

    remain = nullptr;
    remain_rid = nullptr;
    remain_num = 0;
    time_out = false;

    degree_order = nullptr;
    degree_rid = nullptr;
    k_nb = nullptr;
    mrm_cache_budget_bytes = 90ULL * 1024ULL * 1024ULL * 1024ULL;
    kdn_matrix_budget_bytes = 70ULL * 1024ULL * 1024ULL * 1024ULL;
    lb_cache_budget_bytes = 80ULL * 1024ULL * 1024ULL * 1024ULL;
    lb_cache_peak_capacity_bytes = 0;
    lb_cache_cached_vertices = 0;
    lb_cache_budget_reached = false;
    lb_cache_allocation_failed = false;
    salb_seed_limit = 4096;
    salb_seeds_retained = 0;
    salb_seeds_started = 0;
    lb_budget_override_seconds = -1.0;
    lb_budget_seconds = 0.0;
    lb_budget_deadline_seconds = 0.0;
    lb_budget_stage_start_seconds = 0.0;
    lb_budget_reached = false;
    lb_budget_stop_reason = "not-applicable";
    lb_budget_predicted_remaining_seconds = 0.0;
    lb_budget_work_done = 0;
    lb_budget_work_total = 0;
    lb_base_size = 0;
}

void Graph::set_mrm_cache_budget_gb(double budget_gb) {
    if(budget_gb <= 0.0) {
        mrm_cache_budget_bytes = 0;
        return;
    }
    const long double bytes = static_cast<long double>(budget_gb)
            * 1024.0L * 1024.0L * 1024.0L;
    const long double max_bytes = static_cast<long double>(std::numeric_limits<std::uint64_t>::max());
    mrm_cache_budget_bytes = bytes >= max_bytes
            ? std::numeric_limits<std::uint64_t>::max()
            : static_cast<std::uint64_t>(bytes);
}

void Graph::set_kdn_matrix_budget_gb(double budget_gb) {
    if(budget_gb <= 0.0) {
        kdn_matrix_budget_bytes = 0;
        return;
    }
    const long double bytes = static_cast<long double>(budget_gb)
            * 1024.0L * 1024.0L * 1024.0L;
    const long double max_bytes = static_cast<long double>(std::numeric_limits<std::uint64_t>::max());
    kdn_matrix_budget_bytes = bytes >= max_bytes
            ? std::numeric_limits<std::uint64_t>::max()
            : static_cast<std::uint64_t>(bytes);
}

void Graph::set_lb_budget_seconds(double budget_seconds) {
    lb_budget_override_seconds = budget_seconds;
}

void Graph::set_salb_seed_limit(ui limit) {
    salb_seed_limit = limit;
}

void Graph::set_lb_cache_budget_gb(double budget_gb) {
    if(budget_gb == 0.0) {
        lb_cache_budget_bytes = 0;
        return;
    }
    const long double bytes = static_cast<long double>(budget_gb)
            * 1024.0L * 1024.0L * 1024.0L;
    const long double max_bytes = static_cast<long double>(std::numeric_limits<std::uint64_t>::max());
    lb_cache_budget_bytes = bytes >= max_bytes
            ? std::numeric_limits<std::uint64_t>::max()
            : std::max<std::uint64_t>(1, static_cast<std::uint64_t>(bytes));
}

bool Graph::cache_lb_neighborhood(ui vertex, ui first, ui count) {
    const std::uint64_t required_bytes =
            static_cast<std::uint64_t>(count - first) * sizeof(ui);
    if(lb_cache_budget_bytes != 0
            && (lb_cache_peak_capacity_bytes > lb_cache_budget_bytes
                || required_bytes > lb_cache_budget_bytes - lb_cache_peak_capacity_bytes)) {
        lb_cache_budget_reached = true;
        return false;
    }
    // Empty cache at stage entry; range assignment avoids push_back growth.
    // Only complete balls from the BFS scratch area are cached.
    k_nb[vertex].assign(ids + first, ids + count);
    lb_cache_peak_capacity_bytes +=
            static_cast<std::uint64_t>(k_nb[vertex].capacity()) * sizeof(ui);
    ++lb_cache_cached_vertices;
    return true;
}

void Graph::set_bnb_options(const BnbOptions &options) {
    bnb_options = options;
}

Graph::~Graph() {
    close_signal_checkpoint_file();
    if (pstart != nullptr) {
        delete[] pstart;
        pstart = nullptr;
    }
    if (pend != nullptr) {
        delete[] pend;
        pend = nullptr;
    }
    if (edges != nullptr) {
        delete[] edges;
        edges = nullptr;
    }
    if (degree != nullptr) {
        delete[] degree;
        degree = nullptr;
    }
    if (kdegree != nullptr) {
        delete[] kdegree;
        kdegree = nullptr;
    }
    if (visit_stamp != nullptr) {
        delete[] visit_stamp;
        visit_stamp = nullptr;
    }
    if (que != nullptr) {
        delete[] que;
        que = nullptr;
    }

    if (ids != nullptr) {
        delete[] ids;
        ids = nullptr;
    }
    if (rid != nullptr) {
        delete[] rid;
        rid = nullptr;
    }
    if (deleted != nullptr) {
        delete[] deleted;
        deleted = nullptr;
    }
    if (best_solution != nullptr) {
        delete[] best_solution;
        best_solution = nullptr;
    }
    if (remain != nullptr) {
        delete[] remain;
        remain = nullptr;
    }
    if (remain_rid != nullptr) {
        delete[] remain_rid;
        remain_rid = nullptr;
    }
    if (degeneracy != nullptr) {
        delete[] degeneracy;
        degeneracy = nullptr;
    }

    if (degeneracy_order != nullptr) {
        delete[] degeneracy_order;
        degeneracy_order = nullptr;
    }
    if (degeneracy_order_pos != nullptr) {
        delete[] degeneracy_order_pos;
        degeneracy_order_pos = nullptr;
    }
    
    if (s_heap != nullptr) {
        delete s_heap;
        s_heap = nullptr;
    }
    if (k_nb != nullptr) {
        delete[] k_nb;
        k_nb = nullptr;
    }
    if (degree_order != nullptr) {
        delete[] degree_order;
        degree_order = nullptr;
    }
    if (degree_rid != nullptr) {
        delete[] degree_rid;
        degree_rid = nullptr;
    }
}

void Graph::allocateMemory(ui n, ui m) {
    if (n <= 0 || m <= 0)
        return;
    pstart = new ept[n];
    pend = new ept[n];

    edges = new ui[m * 2];
    degree = new ui[n];
    kdegree = new ui[n];

    visit_stamp = new ui[n]();
    que = new ui[n];

    ids = new ui[n];
    rid = new ui[n];
    ids_n = 0;

    deleted = new ui[n];

    time_out = false;

    best_solution_size = 0;
    best_solution = new ui[n];

    s_heap = new ListLinearHeap(n, n - 1);
    degeneracy = new ui[n];
    degeneracy_order = new ui[n];
    degeneracy_order_pos = new ui[n];


    remain = new ui[n];
    remain_rid = new ui[n];
    remain_num = 0;

    k_nb = new vector<ui>[n];
}

void Graph::read_graph() {
    cout << "Reading graph from file " << dir << endl;
    edge_list.clear();
    FILE *f = fopen(dir.c_str(), "r");
    if (f == NULL) {
        printf("Can not open file %s\n", dir.c_str());
        exit(1);
    }

    char line[1024];
    char ch;
    ui n_, m_;

    // 读取文件第一行 "p edge n m"
    while (fgets(line, 1024, f)) {
        if (line[0] == 'p') {
            sscanf(line, "p edge %u %u", &n_, &m_);
            break;
        }
    }
    n = n_;
    m = m_;
    // 分配内存
    allocateMemory(n_, m_);
    n = n_;
    if (output_file.empty()) {
        output_file = initResultfile(output_dir);
        if (output_file.empty()) {
            printf("Error: Cannot open output file %s for writing\n", output_file.c_str());
            fclose(f);
            return;
        }
        register_signal_checkpoint_file(output_file);
        FILE *fp = fopen(output_file.c_str(), "a");
        fprintf(fp, "initialize stage: header end\n");
        fflush(fp);
        fclose(fp);
    }
    ui edge_count = 0;
    ui u, v;
    edge_list.clear();
    edge_list.reserve(m_);
    while (fscanf(f, "%c", &ch) != EOF) {
        if (ch == 'e') {
            int ret = fscanf(f, "%u %u", &u, &v);
            if (ret != 2) {
                printf("Error reading edge format\n");
                break;
            }
            // DIMACS格式顶点编号从1开始，需要减1
            edge_count++;
            u--;
            v--;
            assert(u >= 0 && u < n && v >= 0 && v < n);
            edge_list.push_back(std::make_pair(u, v));
        }
    }
    assert(edge_count == m_);
    fclose(f);
    float density = (float)m_ / (n_ * (n_ - 1) / 2);
    printf("Read graph with %llu vertices and %llu edges and density %f \n", n, m, density);
}

void Graph::load_graph(ui _n, const vector<pair<ui, ui>> &vp) {
    n = _n;
    for (ui i = 0; i < n; i++) {
        remain[i] = remain_rid[i] = i;
        degree[i] = 0;
    }
    for (ui i = 0; i < vp.size(); i++) {
        assert(vp[i].first >= 0 && vp[i].first < n && vp[i].second >= 0 && vp[i].second < n);
        ui a = vp[i].first, b = vp[i].second;
        if (a == b)
            continue;
        degree[a]++;
        degree[b]++;
    }
    pstart[0] = pend[0] = 0;
    for (ui i = 1; i < n; i++) {
        pstart[i] = pstart[i - 1] + degree[i - 1];
        pend[i] = pstart[i];
    }

    for (ept i = 0; i < vp.size(); i++) {
        ui a = vp[i].first, b = vp[i].second;
        if (a == b)
            continue;
        edges[pend[a]++] = b;
        edges[pend[b]++] = a;
        assert(pend[a] <= pstart[a] + degree[a]);
        assert(pend[b] <= pstart[b] + degree[b]);
    }
    // for(ui i = 0; i < n; i++){
    //     if(pstart[i] != pend[i]){
    //         printf("%u %llu %llu\n", i, pstart[i], pend[i]);
    //     }
    // }
    //printf("Finish loading graph\n");
}

void Graph::initialization() {
    // The solver cutoff is wall-clock inclusive from before graph I/O.
    timer.restart();
    read_graph();
    printf("Finish reading graph,past time %.2f\n", timer.elapsed() / 1000000.0);
    if (output_file.empty()) {
        printf("Error: Cannot open output file %s for writing\n", output_file.c_str());
        return;
    }
    FILE *fp = fopen(output_file.c_str(), "a");
    fprintf(fp, "initialize stage: read end\n");
    fprintf(fp, "initialize read time: %.2f\n", timer.elapsed() / 1000000.0);
    fflush(fp);
    fclose(fp);
    // print_edge_list(edge_list);
    load_graph(n, edge_list);
    vector<pair<ui, ui> >().swap(edge_list);
    printf("Finish loading graph,past time %.2f\n", timer.elapsed() / 1000000.0);
    fp = fopen(output_file.c_str(), "a");
    fprintf(fp, "initialize stage: load end\n");
    fprintf(fp, "initialize graph, cost time: %.2f\n", timer.elapsed() / 1000000.0);
    fflush(fp);
    fclose(fp);
}

bool Graph::time_limit_reached(const char *phase) {
    publish_signal_best_size(best_solution_size);
    if(time_out) return true;
    if(stop_requested()) {
        printf("%s interrupted by signal %d\n", phase, static_cast<int>(g_stop_signal));
        fflush(stdout);
        time_out = true;
        return true;
    }
    if(timer.elapsed() / 1000000.0 < time_limit_seconds) return false;
    printf("%s Time out\n", phase);
    time_out = true;
    return true;
}

bool Graph::lb_budget_should_stop(const char *predicted_reason,
        std::uint64_t work_done, std::uint64_t work_total,
        double prediction_margin) {
    if(lb_budget_reached) return true;
    if(time_limit_reached("new_odd_k_LB")) {
        if(lb_budget_stop_reason == "running" || lb_budget_stop_reason == "not-started") {
            lb_budget_stop_reason = "global-timeout";
        }
        return true;
    }
    if(work_total == 0) {
        work_done = lb_budget_work_done;
        work_total = lb_budget_work_total;
    }

    const double now = timer.elapsed() / 1000000.0;
    bool stop = now >= lb_budget_deadline_seconds;
    const double stage_elapsed = now - lb_budget_stage_start_seconds;
    const double budget_remaining = lb_budget_deadline_seconds - now;
    double predicted_remaining = 0.0;
    if(!stop && prediction_margin > 0.0 && work_total > work_done
            && work_done >= 8 && stage_elapsed >= 0.10
            && budget_remaining > 0.0) {
        predicted_remaining = stage_elapsed
                * static_cast<double>(work_total - work_done)
                / static_cast<double>(work_done);
        stop = predicted_remaining > prediction_margin * budget_remaining;
    }
    if(!stop) return false;

    lb_budget_reached = true;
    lb_budget_stop_reason = now >= lb_budget_deadline_seconds
            ? "hard-deadline" : predicted_reason;
    lb_budget_predicted_remaining_seconds = predicted_remaining;
    lb_budget_work_done = work_done;
    lb_budget_work_total = work_total;
    printf("SALB budget stop reason %s work %llu/%llu predicted remaining %.2f budget remaining %.2f\n",
           lb_budget_stop_reason.c_str(),
           static_cast<unsigned long long>(work_done),
           static_cast<unsigned long long>(work_total),
           predicted_remaining, max(0.0, budget_remaining));
    fflush(stdout);
    return true;
}

ui Graph::next_visit_epoch() {
    // ui is unsigned, so wraparound is defined. Epoch zero is reserved for
    // never-visited entries and is restored only once per 2^32 traversals.
    if(++visit_epoch == 0) {
        std::fill(visit_stamp, visit_stamp + n, 0);
        visit_epoch = 1;
    }
    return visit_epoch;
}

void Graph::interrupt(bool exact, bool output_solution, const vector<ui> &solution) {
    publish_signal_best_size(static_cast<ui>(solution.size()));
    printf("final best size %lu\n", solution.size());
    printf("final exact %u\n", exact ? 1 : 0);
    fflush(stdout);

    FILE *fp = fopen(output_file.c_str(), "a");
    if(fp != nullptr) {
        fprintf(fp, "final best size: %lu\n", solution.size());
        fprintf(fp, "final exact: %u\n", exact ? 1 : 0);
        if(output_solution) {
            vector<ui> ordered_solution(solution);
            sort(ordered_solution.begin(), ordered_solution.end());
            fprintf(fp, "final solution size: %lu\n", ordered_solution.size());
            fprintf(fp, "final solution0:");
            for(ui vertex : ordered_solution) fprintf(fp, " %u", vertex);
            fprintf(fp, "\n");
        }
        fflush(fp);
        fclose(fp);
    }
}

ui Graph::k2_base_LB(bool report) {
    ui cnt = 0;
    double beginTime = timer.elapsed() / 1000000.0;
    for (ui i = 0; i < n; i++) {
        if(time_limit_reached("k2_base_LB")) break;
        cnt = extract_k_neighbor_and_store(i, K / 2, ids, rid);
        if (best_solution_size < cnt) {
            best_solution_size = cnt;
            for (ui j = 0; j < cnt; j++) {
                best_solution[j] = ids[j];
            }
        }
    }
    double endTime = timer.elapsed() / 1000000.0;
    if(report) {
        printf("k/2_base_LB size %u\n", best_solution_size);
        FILE *fp = fopen(output_file.c_str(), "a");
        fprintf(fp, "k/2_base_LB size: %u\n", best_solution_size);
        fprintf(fp, "k/2_base_LB cost time: %.2f\n", endTime - beginTime);

        fclose(fp);
        printf("k/2_base_LB cost time: %.2f\n", endTime - beginTime);
    }
    return best_solution_size;
}

ui Graph::odd_k_LB(bool report) {
    if(K % 2 == 0){
        if(report) printf("K is even\n");
        return k2_base_LB(report);
    }
    for(ui i = 0;i < n; i++){
        deleted[i] = 0;
    }
    double beginTime = timer.elapsed() / 1000000.0;
    ui kh = K / 2;
    ui LB = best_solution_size;
    for(ui i = 0;i<n;i++){
        if(time_limit_reached("odd_k_LB")) break;
        k_nb[i].clear();
        ui cnt = extract_k_neighbor_and_store(i, kh, ids, rid);
        if(cnt > best_solution_size){
            best_solution_size = cnt;
            for(ui j = 0;j < cnt;j++)best_solution[j] = ids[j];
        }
        LB = max(LB, cnt);
        if(K >= 5) {
            if(!cache_lb_neighborhood(i, 1, cnt)) return best_solution_size;
        } else {
            for(ui j = 1;j < cnt ;j++) k_nb[i].push_back(ids[j]);
        }
    }

    for(ui i = 0;i < n && !time_out;i++){
        if(time_limit_reached("odd_k_LB")) break;
        ui epoch = next_visit_epoch();
        for(ui j = 0;j < k_nb[i].size();j++){
            ui u = k_nb[i][j];
            visit_stamp[u] = epoch;
            assert(u != i);
        }
        for(ept j = pstart[i];j < pend[i];j++){
            if(j != pstart[i] && ((j - pstart[i]) & 4095) == 0 && time_limit_reached("odd_k_LB")) break;
            ui v = edges[j];
            ui cnt = 0;
            if(v < i){
                if(k_nb[i].size() + k_nb[v].size() <= LB) continue;
                for(ui k = 0;k < k_nb[v].size();k++){
                    if(k != 0 && (k & 4095) == 0 && time_limit_reached("odd_k_LB")) break;
                    ui u = k_nb[v][k];
                    if(visit_stamp[u] == epoch) cnt++;
                }
                if(time_out) break;
                if(k_nb[i].size() + k_nb[v].size() - cnt > LB){
                    LB = k_nb[i].size() + k_nb[v].size() - cnt;
                    ui sumn = 0;
                    for(ui u : k_nb[i]) best_solution[sumn++] = u;
                    for(ui u : k_nb[v]) {
                        if(visit_stamp[u] != epoch) best_solution[sumn++] = u;
                    }
                    best_solution_size = sumn;
                    if(sumn!=LB){
                        printf("Error: %u %u %lu\n", sumn, LB, k_nb[i].size() + k_nb[v].size() - cnt);
                        assert(sumn == LB);
                    }
                }
            }
        }
    }
    if(report) {
        printf("Odd k_LB size %u\n", LB);
        FILE *fp = fopen(output_file.c_str(), "a");
        fprintf(fp, "odd_LB size: %u\n", LB);
        fprintf(fp, "odd_LB cost time: %.2f\n", timer.elapsed() / 1000000.0 - beginTime);
        fclose(fp);
    }
    return LB;
}




ui Graph::new_odd_k3_LB(bool report){
    for(ui i = 0;i < n; i++){
        deleted[i] = 0;
    }
    double beginTime = timer.elapsed() / 1000000.0;
    ui LB = best_solution_size;

    vector<ui> cover_mark(n, 0);
    vector<ui> solution_mark(n, 0);
    vector<ui> neighbor_mark(n, 0);
    vector<ui> center_mark(n, 0);
    ui cover_stamp = 0;
    ui solution_stamp = 0;
    ui neighbor_stamp = 0;
    ui center_stamp = 0;
    auto next_marker_stamp = [](vector<ui> &marks, ui &stamp) {
        if(++stamp == 0) {
            fill(marks.begin(), marks.end(), 0);
            stamp = 1;
        }
    };

    auto add_closed_to_cover = [&](ui c, ui &cnt) {
        if(cover_mark[c] != cover_stamp) {
            cover_mark[c] = cover_stamp;
            cnt++;
        }
        for(ept e = pstart[c]; e < pend[c]; e++) {
            ui x = edges[e];
            if(cover_mark[x] != cover_stamp) {
                cover_mark[x] = cover_stamp;
                cnt++;
            }
        }
    };

    auto append_closed_to_cover = [&](ui c, vector<ui> &vertices) {
        if(cover_mark[c] != cover_stamp) {
            cover_mark[c] = cover_stamp;
            vertices.push_back(c);
        }
        for(ept e = pstart[c]; e < pend[c]; e++) {
            ui x = edges[e];
            if(cover_mark[x] != cover_stamp) {
                cover_mark[x] = cover_stamp;
                vertices.push_back(x);
            }
        }
    };

    auto closed_gain = [&](ui c) -> ui {
        ui gain = 0;
        if(cover_mark[c] != cover_stamp) gain++;
        for(ept e = pstart[c]; e < pend[c]; e++) {
            if(e != pstart[c] && ((e - pstart[c]) & 4095) == 0 && lb_budget_should_stop()) break;
            if(cover_mark[edges[e]] != cover_stamp) gain++;
        }
        return gain;
    };

    auto save_solution_from_two_balls = [&](ui a, ui b, ui size) {
        next_marker_stamp(solution_mark, solution_stamp);
        best_solution_size = 0;
        if(solution_mark[a] != solution_stamp) {
            solution_mark[a] = solution_stamp;
            best_solution[best_solution_size++] = a;
        }
        for(ept e = pstart[a]; e < pend[a]; e++) {
            ui x = edges[e];
            if(solution_mark[x] != solution_stamp) {
                solution_mark[x] = solution_stamp;
                best_solution[best_solution_size++] = x;
            }
        }
        if(solution_mark[b] != solution_stamp) {
            solution_mark[b] = solution_stamp;
            best_solution[best_solution_size++] = b;
        }
        for(ept e = pstart[b]; e < pend[b]; e++) {
            ui x = edges[e];
            if(solution_mark[x] != solution_stamp) {
                solution_mark[x] = solution_stamp;
                best_solution[best_solution_size++] = x;
            }
        }
        assert(best_solution_size == size);
        LB = size;
    };

    auto save_solution_from_vertices = [&](const vector<ui> &vertices, ui size) {
        best_solution_size = 0;
        for(ui x : vertices) best_solution[best_solution_size++] = x;
        assert(best_solution_size == size);
        LB = size;
    };

    struct Seed {
        ui score;
        ui u;
        ui v;
    };
    vector<Seed> seeds;
    const ui seed_limit = salb_seed_limit;
    auto worse_seed = [](const Seed &a, const Seed &b) {
        return a.score > b.score;
    };
    auto push_seed = [&](ui score, ui u, ui v) {
        Seed seed = {score, u, v};
        if(seeds.size() < seed_limit) {
            seeds.push_back(seed);
            push_heap(seeds.begin(), seeds.end(), worse_seed);
        } else if(!seeds.empty() && score > seeds.front().score) {
            pop_heap(seeds.begin(), seeds.end(), worse_seed);
            seeds.back() = seed;
            push_heap(seeds.begin(), seeds.end(), worse_seed);
        }
    };

    for(ui i = 0;i < n;i++){
        if((i & 127) == 0 && time_limit_reached("new_odd_k_LB")) break;
        ui cnt = 0;
        next_marker_stamp(cover_mark, cover_stamp);
        add_closed_to_cover(i, cnt);
        if(cnt > LB) {
            save_solution_from_two_balls(i, i, cnt);
        }
    }

    for(ui i = 0;i < n && !time_out;i++){
        if(time_limit_reached("new_odd_k_LB")) break;
        ui base_size = 0;
        next_marker_stamp(cover_mark, cover_stamp);
        add_closed_to_cover(i, base_size);
        for(ept j = pstart[i];j < pend[i];j++){
            if(j != pstart[i] && ((j - pstart[i]) & 4095) == 0 && time_limit_reached("new_odd_k_LB")) break;
            ui v = edges[j];
            if(v < i){
                const std::uint64_t union_upper = static_cast<std::uint64_t>(base_size)
                        + static_cast<std::uint64_t>(degree[v]) + 1ULL;
                const bool can_enter_seed_heap = seeds.size() < seed_limit
                        || (!seeds.empty() && union_upper > seeds.front().score);
                if(union_upper <= LB && !can_enter_seed_heap) continue;
                ui cnt = base_size;
                next_marker_stamp(neighbor_mark, neighbor_stamp);
                auto count_if_outside_base = [&](ui x) {
                    if(neighbor_mark[x] == neighbor_stamp) return;
                    neighbor_mark[x] = neighbor_stamp;
                    if(cover_mark[x] != cover_stamp) cnt++;
                };
                count_if_outside_base(v);
                for(ept e = pstart[v]; e < pend[v]; e++) {
                    if(e != pstart[v] && ((e - pstart[v]) & 4095) == 0
                            && time_limit_reached("new_odd_k_LB")) break;
                    count_if_outside_base(edges[e]);
                }
                if(time_out) break;
                if(cnt > LB) save_solution_from_two_balls(i, v, cnt);
                push_seed(cnt, i, v);
            }
        }
    }

    lb_base_size = LB;
    lb_budget_work_done = 0;
    lb_budget_work_total = seeds.size();
    salb_seeds_retained = static_cast<ui>(seeds.size());
    if(!time_out) {
        lb_budget_stage_start_seconds = timer.elapsed() / 1000000.0;
        const double global_remaining = max(0.0,
                time_limit_seconds - lb_budget_stage_start_seconds);
        lb_budget_seconds = min(lb_budget_seconds, global_remaining);
        lb_budget_deadline_seconds = lb_budget_stage_start_seconds + lb_budget_seconds;
        lb_budget_stop_reason = "running";
        if(lb_budget_seconds <= 0.0) {
            lb_budget_reached = true;
            lb_budget_stop_reason = "disabled";
        }
    }

    sort(seeds.begin(), seeds.end(), [](const Seed &a, const Seed &b) {
        return a.score > b.score;
    });
    vector<ui> covered_vertices;
    vector<ui> cand;
    vector<ui> next_cand;
    struct LazyCandidate {
        ui vertex;
        ui gain;
        ui ball_size;
        ui rank;
        ui evaluated_round;
    };
    auto lower_candidate_priority = [](const LazyCandidate &a, const LazyCandidate &b) {
        if(a.gain != b.gain) return a.gain < b.gain;
        if(a.ball_size != b.ball_size) return a.ball_size < b.ball_size;
        return a.rank > b.rank;
    };
    vector<LazyCandidate> candidate_heap;
    const ui lazy_candidate_threshold = 64;
    unsigned long long candidate_checks = 0;
    for(ui si = 0; si < seeds.size() && !time_out && !lb_budget_reached; si++) {
        if(lb_budget_should_stop()) break;
        ++salb_seeds_started;
        ui u = seeds[si].u;
        ui v = seeds[si].v;

        next_marker_stamp(cover_mark, cover_stamp);
        covered_vertices.clear();
        append_closed_to_cover(u, covered_vertices);
        append_closed_to_cover(v, covered_vertices);
        if(covered_vertices.size() > LB) {
            save_solution_from_vertices(covered_vertices, (ui)covered_vertices.size());
        }

        next_marker_stamp(center_mark, center_stamp);
        center_mark[u] = center_stamp;
        center_mark[v] = center_stamp;

        next_marker_stamp(neighbor_mark, neighbor_stamp);
        for(ept e = pstart[u]; e < pend[u]; e++) neighbor_mark[edges[e]] = neighbor_stamp;
        cand.clear();
        for(ept e = pstart[v]; e < pend[v]; e++) {
            ui x = edges[e];
            if(x != u && x != v && neighbor_mark[x] == neighbor_stamp) cand.push_back(x);
        }

        bool use_lazy_gain = cand.size() > lazy_candidate_threshold;
        ui active_candidate_stamp = 0;
        ui gain_round = 0;
        candidate_heap.clear();
        if(use_lazy_gain) {
            next_marker_stamp(neighbor_mark, neighbor_stamp);
            active_candidate_stamp = neighbor_stamp;
            for(ui x : cand) neighbor_mark[x] = active_candidate_stamp;

            candidate_heap.reserve(cand.size());
            for(ui rank = 0; rank < cand.size(); rank++) {
                if((candidate_checks++ & 1023) == 0 && lb_budget_should_stop()) break;
                ui w = cand[rank];
                if(center_mark[w] == center_stamp) continue;
                ui gain = closed_gain(w);
                if(time_out || lb_budget_reached) break;
                candidate_heap.push_back({w, gain, degree[w] + 1, rank, gain_round});
            }
            if(time_out || lb_budget_reached) break;
            make_heap(candidate_heap.begin(), candidate_heap.end(), lower_candidate_priority);
        }

        while(!cand.empty()) {
            ui best = n;
            ui best_gain = 0;
            ui best_ball_size = 0;
            if(use_lazy_gain) {
                while(!candidate_heap.empty()) {
                    pop_heap(candidate_heap.begin(), candidate_heap.end(), lower_candidate_priority);
                    LazyCandidate current = candidate_heap.back();
                    candidate_heap.pop_back();
                    if(neighbor_mark[current.vertex] != active_candidate_stamp
                            || center_mark[current.vertex] == center_stamp) {
                        continue;
                    }
                    if(current.evaluated_round != gain_round) {
                        if((candidate_checks++ & 1023) == 0 && lb_budget_should_stop()) break;
                        current.gain = closed_gain(current.vertex);
                        if(time_out || lb_budget_reached) break;
                        current.evaluated_round = gain_round;
                        candidate_heap.push_back(current);
                        push_heap(candidate_heap.begin(), candidate_heap.end(), lower_candidate_priority);
                        continue;
                    }
                    best = current.vertex;
                    best_gain = current.gain;
                    best_ball_size = current.ball_size;
                    break;
                }
            } else {
                for(ui w : cand) {
                    if((candidate_checks++ & 1023) == 0 && lb_budget_should_stop()) break;
                    if(center_mark[w] == center_stamp) continue;
                    ui gain = closed_gain(w);
                    if(time_out || lb_budget_reached) break;
                    ui ball_size = degree[w] + 1;
                    if(gain > best_gain || (gain == best_gain && ball_size > best_ball_size)) {
                        best = w;
                        best_gain = gain;
                        best_ball_size = ball_size;
                    }
                }
            }
            if(time_out || lb_budget_reached) break;
            if(best == n || best_gain == 0) break;

            center_mark[best] = center_stamp;
            append_closed_to_cover(best, covered_vertices);
            if(covered_vertices.size() > LB) {
                save_solution_from_vertices(covered_vertices, (ui)covered_vertices.size());
            }

            next_marker_stamp(neighbor_mark, neighbor_stamp);
            for(ept e = pstart[best]; e < pend[best]; e++) neighbor_mark[edges[e]] = neighbor_stamp;
            next_cand.clear();
            for(ui x : cand) {
                if(x != best && center_mark[x] != center_stamp && neighbor_mark[x] == neighbor_stamp) {
                    next_cand.push_back(x);
                }
            }
            cand.swap(next_cand);
            if(use_lazy_gain) {
                next_marker_stamp(neighbor_mark, neighbor_stamp);
                active_candidate_stamp = neighbor_stamp;
                for(ui x : cand) neighbor_mark[x] = active_candidate_stamp;
                gain_round++;
            }
        }
        if(time_out || lb_budget_reached) break;
        lb_budget_work_done = si + 1;
        // The default research-demo mode has no SALB-specific cutoff: let it
        // run until completion or the global solver deadline.  Explicit
        // budgets retain the predictive guard so they remain real budgets.
        const double prediction_margin = lb_budget_override_seconds >= 0.0 ? 1.35 : 0.0;
        if(lb_budget_should_stop("predicted-overrun", lb_budget_work_done,
                lb_budget_work_total, prediction_margin)) break;
    }

    if(!time_out && !lb_budget_reached) {
        lb_budget_stop_reason = "completed";
        lb_budget_work_done = lb_budget_work_total;
    }

    if(report) {
        printf("New_odd_k_LB size %u\n", LB);
        FILE *fp = fopen(output_file.c_str(), "a");
        fprintf(fp, "new_odd_LB size: %u\n", LB);
        fprintf(fp, "new_odd_LB seeds: %lu\n", seeds.size());
        fprintf(fp, "new_odd_LB cost time: %.2f\n", timer.elapsed() / 1000000.0 - beginTime);
        fclose(fp);
    }
    return LB;
}

ui Graph::new_odd_k_LB(bool report){
    if(K % 2 == 0){
        if(report) printf("K is even\n");
        return k2_base_LB(report);
    }
    if(K == 3){
        return new_odd_k3_LB(report);
    }
    for(ui i = 0;i < n; i++){
        deleted[i] = 0;
    }
    double beginTime = timer.elapsed() / 1000000.0;
    ui kh = K / 2;
    ui LB = best_solution_size;

    vector<ui> cover_mark(n, 0);
    vector<ui> solution_mark(n, 0);
    vector<ui> neighbor_mark(n, 0);
    vector<ui> center_mark(n, 0);
    ui cover_stamp = 0;
    ui solution_stamp = 0;
    ui neighbor_stamp = 0;
    ui center_stamp = 0;

    auto save_solution_from_two_balls = [&](ui a, ui b, ui size) {
        solution_stamp++;
        best_solution_size = 0;
        for(ui x : k_nb[a]) {
            if(solution_mark[x] != solution_stamp) {
                solution_mark[x] = solution_stamp;
                best_solution[best_solution_size++] = x;
            }
        }
        for(ui x : k_nb[b]) {
            if(solution_mark[x] != solution_stamp) {
                solution_mark[x] = solution_stamp;
                best_solution[best_solution_size++] = x;
            }
        }
        assert(best_solution_size == size);
        LB = size;
    };

    auto save_solution_from_vertices = [&](const vector<ui> &vertices, ui size) {
        best_solution_size = 0;
        for(ui x : vertices) best_solution[best_solution_size++] = x;
        assert(best_solution_size == size);
        LB = size;
    };

    struct Seed {
        ui score;
        ui u;
        ui v;
    };
    vector<Seed> seeds;
    const ui seed_limit = salb_seed_limit;
    auto worse_seed = [](const Seed &a, const Seed &b) {
        return a.score > b.score;
    };
    auto push_seed = [&](ui score, ui u, ui v) {
        Seed seed = {score, u, v};
        if(seeds.size() < seed_limit) {
            seeds.push_back(seed);
            push_heap(seeds.begin(), seeds.end(), worse_seed);
        } else if(!seeds.empty() && score > seeds.front().score) {
            pop_heap(seeds.begin(), seeds.end(), worse_seed);
            seeds.back() = seed;
            push_heap(seeds.begin(), seeds.end(), worse_seed);
        }
    };

    for(ui i = 0;i<n;i++){
        if(time_limit_reached("new_odd_k_LB")) break;
        k_nb[i].clear();
        ui cnt = extract_k_neighbor_and_store(i, kh, ids, rid);
        if(cnt > best_solution_size){
            best_solution_size = cnt;
            for(ui j = 0;j < cnt;j++)best_solution[j] = ids[j];
        }
        LB = max(LB, cnt);
        // Retain this complete ball even when it cannot fit in the cache.
        if(!cache_lb_neighborhood(i, 0, cnt)) return best_solution_size;
    }

    for(ui i = 0;i < n && !time_out;i++){
        if(time_limit_reached("new_odd_k_LB")) break;
        for(ept j = pstart[i];j < pend[i];j++){
            if(j != pstart[i] && ((j - pstart[i]) & 4095) == 0 && time_limit_reached("new_odd_k_LB")) break;
            ui v = edges[j];
            if(v < i){
                ui cnt = 0;
                cover_stamp++;
                for(ui x : k_nb[i]) {
                    if(cover_mark[x] != cover_stamp) {
                        cover_mark[x] = cover_stamp;
                        cnt++;
                    }
                }
                for(ui x : k_nb[v]) {
                    if(cover_mark[x] != cover_stamp) {
                        cover_mark[x] = cover_stamp;
                        cnt++;
                    }
                }
                if(cnt > LB) save_solution_from_two_balls(i, v, cnt);
                push_seed(cnt, i, v);
            }
        }
    }

    sort(seeds.begin(), seeds.end(), [](const Seed &a, const Seed &b) {
        return a.score > b.score;
    });
    vector<ui> covered_vertices;
    vector<ui> cand;
    vector<ui> next_cand;
    unsigned long long candidate_checks = 0;
    salb_seeds_retained = static_cast<ui>(seeds.size());
    for(ui si = 0; si < seeds.size() && !time_out; si++) {
        if(time_limit_reached("new_odd_k_LB")) break;
        ++salb_seeds_started;
        ui u = seeds[si].u;
        ui v = seeds[si].v;

        cover_stamp++;
        covered_vertices.clear();
        for(ui x : k_nb[u]) {
            if(cover_mark[x] != cover_stamp) {
                cover_mark[x] = cover_stamp;
                covered_vertices.push_back(x);
            }
        }
        for(ui x : k_nb[v]) {
            if(cover_mark[x] != cover_stamp) {
                cover_mark[x] = cover_stamp;
                covered_vertices.push_back(x);
            }
        }
        if(covered_vertices.size() > LB) {
            save_solution_from_vertices(covered_vertices, (ui)covered_vertices.size());
        }

        center_stamp++;
        center_mark[u] = center_stamp;
        center_mark[v] = center_stamp;

        neighbor_stamp++;
        for(ept e = pstart[u]; e < pend[u]; e++) neighbor_mark[edges[e]] = neighbor_stamp;
        cand.clear();
        for(ept e = pstart[v]; e < pend[v]; e++) {
            ui x = edges[e];
            if(x != u && x != v && neighbor_mark[x] == neighbor_stamp) cand.push_back(x);
        }

        while(!cand.empty()) {
            ui best = n;
            ui best_gain = 0;
            ui best_ball_size = 0;
            for(ui w : cand) {
                if((candidate_checks++ & 1023) == 0 && time_limit_reached("new_odd_k_LB")) break;
                if(center_mark[w] == center_stamp) continue;
                ui gain = 0;
                ui scanned = 0;
                for(ui x : k_nb[w]) {
                    if((++scanned & 4095) == 0 && time_limit_reached("new_odd_k_LB")) break;
                    if(cover_mark[x] != cover_stamp) gain++;
                }
                if(time_out) break;
                if(gain > best_gain || (gain == best_gain && k_nb[w].size() > best_ball_size)) {
                    best = w;
                    best_gain = gain;
                    best_ball_size = (ui)k_nb[w].size();
                }
            }
            if(time_out) break;
            if(best == n || best_gain == 0) break;

            center_mark[best] = center_stamp;
            for(ui x : k_nb[best]) {
                if(cover_mark[x] != cover_stamp) {
                    cover_mark[x] = cover_stamp;
                    covered_vertices.push_back(x);
                }
            }
            if(covered_vertices.size() > LB) {
                save_solution_from_vertices(covered_vertices, (ui)covered_vertices.size());
            }

            neighbor_stamp++;
            for(ept e = pstart[best]; e < pend[best]; e++) neighbor_mark[edges[e]] = neighbor_stamp;
            next_cand.clear();
            for(ui x : cand) {
                if(x != best && center_mark[x] != center_stamp && neighbor_mark[x] == neighbor_stamp) {
                    next_cand.push_back(x);
                }
            }
            cand.swap(next_cand);
        }
    }

    if(report) {
        printf("New_odd_k_LB size %u\n", LB);
        FILE *fp = fopen(output_file.c_str(), "a");
        fprintf(fp, "new_odd_LB size: %u\n", LB);
        fprintf(fp, "new_odd_LB seeds: %lu\n", seeds.size());
        fprintf(fp, "new_odd_LB cost time: %.2f\n", timer.elapsed() / 1000000.0 - beginTime);
        fclose(fp);
    }
    return LB;
}

ui Graph::DROP_base_LB() {
    double beginTime = timer.elapsed() / 1000000.0;
    for (ui i = 0; i < n; i++) {
        deleted[i] = 0;
    }
    remain_num = n;
    for (ui i = 0; i < n; i++) {
        ui u = n;
        ui min_kdegree = n;
        for (ui j = 0; j < remain_num; j++) {
            kdegree[remain[j]] = extract_k_neighbor(remain[j], K) - 1;
            if (kdegree[remain[j]] < min_kdegree) {
                min_kdegree = kdegree[remain[j]];
                u = remain[j];
            }
        }
        if(timer.elapsed() / 1000000.0 - beginTime > time_limit_seconds){
            printf("DROP Time out\n");
            time_out = true;
            break;
        }
        assert(u < n);
        if (min_kdegree == remain_num - 1)
            break;
        deleted[u] = 1;
        //if(remain_num%100==0)printf("DROP %u remain %u\n",u,remain_num);
        remain_num--;
        remain_rid[remain[remain_num]] = remain_rid[u];
        remain[remain_rid[u]] = remain[remain_num];
        remain_rid[u] = remain_num;
        remain[remain_num] = u;
    }
    if(time_out){
        return 0;
    }
    printf("DROP_base_LB size %u\n", remain_num);
    for (ui i = 0; i < remain_num; i++) {
        assert(deleted[remain[i]] == 0);
        //printf("%u ", remain[i]);
    }
    for(ui i = 0; i < remain_num; i++){
        ui cnt = extract_k_neighbor(remain[i], K);
        if(cnt < remain_num){
            printf("DROP Error: %u %u\n", remain[i], cnt);
            break;
        }
    }
    if (remain_num > best_solution_size) {
        best_solution_size = remain_num;
        for (ui i = 0; i < remain_num; i++) {
            best_solution[i] = remain[i];
        }
    }
    return remain_num;
}

ui Graph::DROP_array(ui _idn,ui *_id,ui *_rid,double time_limit = 3600.0){
    for(ui i = 0; i < n; i++){
        deleted[i] = 1;
    }
    for(ui i = 0; i < _idn; i++){
        deleted[_id[i]] = 0;
    }
    bool _time_out = false;
    double timestamp = timer.elapsed() / 1000000.0;
    remain_num = _idn;
    for(ui i = 0;i < _idn; i++){
        ui min_k_degree = n;
        ui u = n;
        for(ui j = 0; j < remain_num; j++){
            ui udegree = extract_k_neighbor(_id[j], K) - 1;
            if(udegree < min_k_degree){
                min_k_degree = udegree;
                u = _id[j];
            }
        }
        if(timer.elapsed() / 1000000.0 - timestamp > time_limit){
            printf("DROP Time out\n");
            _time_out = true;
            break;
        }
        if(min_k_degree == remain_num - 1) break;
        deleted[u] = 1;
        remain_num--;
        _rid[_id[remain_num]] = _rid[u];
        _id[_rid[u]] = _id[remain_num];
        _rid[u] = remain_num;
        _id[remain_num] = u;
    }
    if(_time_out){
        return 0;
    }
    if (remain_num > best_solution_size) {
        best_solution_size = remain_num;
        for (ui i = 0; i < remain_num; i++) {
            best_solution[i] = _id[i];
        }
    }
    for (ui i = 0; i < remain_num; i++) {
        assert(deleted[_id[i]] == 0);
    }
    return remain_num;
}

ui Graph::IDROP_base_LB(){
    double beginTime = timer.elapsed() / 1000000.0;
    ui best_IDROP_LB = 0;
    for(ui i = 0;i < n; i++){
        for(ui j = 0; j < n; j++){
            deleted[j] = 0;
        }
        ids_n = extract_k_neighbor_and_store(i, K, ids, rid);
        if(ids_n < best_IDROP_LB) continue;
        ui cnt = DROP_array(ids_n, ids, rid);
        //printf("IDROP_LB %u size %u\n", i, cnt);
        if(timer.elapsed() / 1000000.0 - beginTime > 3600.0){
            printf("IDROP Time out\n");
            time_out = true;
            break;
        }
        if(cnt > best_IDROP_LB){
            best_IDROP_LB = cnt;
            
        }
        if(cnt >= best_solution_size){
            best_solution_size = cnt;
            for(ui j = 0; j < cnt; j++){
                best_solution[j] = ids[j];
                
            }
        }
        
    }
    //printf("IDROP_LB size %u\n", best_IDROP_LB);
    return best_IDROP_LB;
}

void Graph::print_solution(){
    printf("solution size %u\n", best_solution_size);
    for(ui i = 0; i < best_solution_size; i++){
        printf("%u ", best_solution[i]);
    }
    printf("\n");
}

ui Graph::extract_k_neighbor(ui u, ui k) {
    ui epoch = next_visit_epoch();
    ui head = 0, tail = 0;
    que[tail++] = u;
    visit_stamp[u] = epoch;
    for(ui depth = 0; depth < k && head < tail; depth++) {
        ui level_end = tail; // freeze the current BFS frontier
        while(head < level_end) {
            ui v = que[head++];
            for (ept i = pstart[v]; i < pend[v]; i++) {
                ui w = edges[i];
                if (deleted[w] || visit_stamp[w] == epoch)
                    continue;
                visit_stamp[w] = epoch;
                que[tail++] = w;
            }
        }
    }
    return tail;
}

ui Graph::extract_k_neighbor_and_store(ui u, ui k, ui *ids_l, ui *rid_l) {
    ui epoch = next_visit_epoch();
    ui head = 0, tail = 0;
    ids_l[tail] = u;
    rid_l[u] = tail++;
    visit_stamp[u] = epoch;
    for(ui depth = 0; depth < k && head < tail; depth++) {
        ui level_end = tail; // freeze the current BFS frontier
        while(head < level_end) {
            ui v = ids_l[head++];
            for (ept i = pstart[v]; i < pend[v]; i++) {
                ui w = edges[i];
                if (deleted[w] || visit_stamp[w] == epoch)
                    continue;
                visit_stamp[w] = epoch;
                ids_l[tail] = w;
                rid_l[w] = tail++;
            }
        }
    }
    return tail;
}

void Graph::vertex_to_edge(ui num, ui *list, ui *rid,std::vector<std::pair<ui, ui>> &vp) {
    vp.clear();
    ui epoch = next_visit_epoch();
    for (ui i = 0; i < num; i++) {
        if((i & 4095U) == 0 && time_limit_reached("vertex_to_edge")) return;
        visit_stamp[list[i]] = epoch;
    }
    for (ui i = 0; i < num; i++) {
        if((i & 127U) == 0 && time_limit_reached("vertex_to_edge")) return;
        for (ept j = pstart[list[i]]; j < pend[list[i]]; j++) {
            if((j & 4095UL) == 0 && time_limit_reached("vertex_to_edge")) return;
            ui v = edges[j];
            if (v < list[i] && visit_stamp[v] == epoch) {
                vp.push_back(std::make_pair(rid[list[i]], rid[v]));
            }
        }
    }
    // kDN maintains one linked-list entry per ordered vertex pair.  Preserve
    // that simple-graph contract even when the input adjacency contains
    // parallel edges.
    std::sort(vp.begin(), vp.end());
    vp.erase(std::unique(vp.begin(), vp.end()), vp.end());
}

// void Graph::kclub_exact() {
//     DROP_BB_matrix *solver = new DROP_BB_matrix(n, m, dir.c_str(), output_file, K, (double)time_limit_seconds);
//     timer.restart();
//     for (ui i = 0; i < n; i++)
//         deleted[i] = 0;
//     k2_base_LB();
//     ui max_k_neighbor = 0;
//     for (ui i = 0; i < n; i++) {
//         ui cnt = extract_k_neighbor(i, K);
//         if (cnt <= best_solution_size || cnt <= 1) {
//             deleted[i] = 1;
//             continue;
//         }
//         max_k_neighbor = max(max_k_neighbor, cnt);
//     }
//     printf("Max k-neighbor: %u\n", max_k_neighbor);
//     DROP_base_LB();
//     for (ui i = 0; i < n; i++)
//         deleted[i] = 0;
//     solver->allocateMemory(max_k_neighbor + 10, m);
//     solver->init_solution(best_solution_size, best_solution);
//     std::vector<std::pair<ui, ui>> vp;
//     for (ui i = 0; i < n; i++) {
//         if (deleted[i])
//             continue;
//         if (timer.elapsed() / 1000000.0 > time_limit_seconds)
//             break;
//         ui cnt = extract_k_neighbor_and_store(i, K, ids, rid);
//         if (cnt <= solver->get_best_solution_size() || cnt <= 1 || cnt <= best_solution_size) {
//             deleted[i] = 1;
//             continue;
//         }
//         printf("Start kclub_exact %u size %u\n", i, cnt);
//         vp.clear();
//         vertex_to_edge(cnt, ids, vp);
//         solver->loadgraph(ids, rid, cnt, vp);
//         solver->kClub(timer);
//         deleted[i] = 1;
//     }
//     solver->print_solution(timer);
//     delete solver;
// }

void Graph::explore_k_neighbor() {
    for(ui i = 0; i < n; i++){
        deleted[i] = 0;
    }
    ui max_k_neighbor = 0;
    long long average_k_neighbor = 0;
    for (ui i = 0; i < n; i++) {
        ui cnt = extract_k_neighbor(i, K);
        max_k_neighbor = max(max_k_neighbor, cnt);
        average_k_neighbor += cnt;
    }
    double kn_time = timer.elapsed() / 1000000.0;

    double kedge_density = (double)average_k_neighbor / (n * (n - 1));
    ui LB = 0;
    for (ui i = 0; i < n; i++) {
        ui cnt = extract_k_neighbor(i, K/2);
        LB = max(LB, cnt);
    }

    double LB_time = timer.elapsed() / 1000000.0 - kn_time;
    printf("Max k-neighbor: %u\n", max_k_neighbor);
    printf("sum k-neighbor: %lld\n", average_k_neighbor);
    printf("Average k-neighbor: %lld\n", average_k_neighbor / n);
    printf("k-edge density: %f\n", kedge_density);

    ui max_k_neighbor_after_prune = 0;
    long long average_k_neighbor_after_prune = 0;
    for(ui i = 0; i < n; i++){
        if(deleted[i]) continue;
        ui cnt = extract_k_neighbor(i, K);
        max_k_neighbor_after_prune = max(max_k_neighbor_after_prune, cnt);
        average_k_neighbor_after_prune += cnt;
        if(cnt <= 1) {
            deleted[i] = 1;
            continue;
        }
        if(cnt <= LB){  
            deleted[i] = 1;
            continue;
        }
    }
    
    double prune_time = timer.elapsed() / 1000000.0 - kn_time - LB_time;

    // 打开文件
    FILE *fp = fopen(output_file.c_str(), "a");
    if (fp == NULL) {
        printf("Error: Cannot open file %s for writing\n", output_file.c_str());
        return;
    }

    fprintf(fp, "Max k-neighbor: %u\n", max_k_neighbor);
    fprintf(fp, "sum k-neighbor: %lld\n", average_k_neighbor);
    fprintf(fp, "Average k-neighbor: %lld\n", average_k_neighbor / n);
    fprintf(fp, "k-edge density: %.3f\n", kedge_density);
    fprintf(fp, "kN cost time: %.2f\n", kn_time);
    fprintf(fp, "k/2 LB: %u\n", LB);
    fprintf(fp, "k/2 LB cost time: %.2f\n", LB_time);
    fprintf(fp, "Max k-neighbor after prune: %u\n", max_k_neighbor_after_prune);
    fprintf(fp, "sum k-neighbor after prune: %lld\n", average_k_neighbor_after_prune);
    fprintf(fp, "Average k-neighbor after prune: %lld\n", average_k_neighbor_after_prune / n);
    fprintf(fp, "Prune cost time: %.2f\n", prune_time);
    fclose(fp);
}

std::string Graph::initResultfile(const std::string &result_dir) {
    struct stat info;
    if (stat(result_dir.c_str(), &info) != 0 || !(info.st_mode & S_IFDIR)) {
// 目录不存在，创建它
#ifdef _WIN32
        _mkdir(result_dir.c_str());
#else
        mkdir(result_dir.c_str(), 0755);
#endif
    }

    // 从文件路径中提取文件名
    std::string base_filename = dir;
    size_t last_slash_pos = base_filename.find_last_of("/\\");
    if (last_slash_pos != std::string::npos) {
        base_filename = base_filename.substr(last_slash_pos + 1);
    }

    // 移除可能的扩展名
    size_t dot_pos = base_filename.find_last_of(".");
    if (dot_pos != std::string::npos) {
        base_filename = base_filename.substr(0, dot_pos);
    }

    // 构造结果文件名
    std::string result_file = result_dir + "/" + base_filename + "_k" + std::to_string(K) + "_result.txt";

    // 打开文件
    FILE *fp = fopen(result_file.c_str(), "w");
    if (fp == NULL) {
        printf("Error: Cannot open file %s for writing\n", result_file.c_str());
        return "";
    }

    // output the basic information of the graph
    fprintf(fp, "fileName: %s\n", dir.c_str());
    fprintf(fp, "vertices: %lld\n", n);
    fprintf(fp, "edges: %lld\n", m);
    fprintf(fp, "density: %lf\n", (double)m / (n * (n - 1) / 2));
    fprintf(fp, "k value: %d\n", K);

    fclose(fp);
    return result_file;
}

void Graph::LB_cmp(){
    timer.restart();
    for (ui i = 0; i < n; i++) {
        deleted[i] = 0;
    }
    k2_base_LB();
    printf("k2_base_LB cost time %.2f\n", timer.elapsed() / 1000000.0);
    FILE *fp = fopen(output_file.c_str(), "a");
    fprintf(fp, "k2_base_LB cost time: %.2f\n", timer.elapsed() / 1000000.0);
    fprintf(fp, "k2_base_LB size: %u\n", best_solution_size);
    fclose(fp);
    timer.restart();
    DROP_base_LB();
    printf("DROP_base_LB cost time %.2f\n", timer.elapsed() / 1000000.0);   
    fp = fopen(output_file.c_str(), "a");
    fprintf(fp, "DROP_base_LB cost time: %.2f\n", timer.elapsed() / 1000000.0);
    fprintf(fp, "DROP_base_LB size: %u\n", best_solution_size);
    fclose(fp);
}

void Graph::init_solution(){
    timer.restart();

    k2_base_LB();
    double k2_time = timer.elapsed() / 1000000.0;
    printf("k2_base_LB cost time %.2f\n", k2_time );
    ui k2_LB = best_solution_size;

    ui DROP_LB = DROP_base_LB();
    double DROP_time = timer.elapsed() / 1000000.0 ;
    printf("DROP_base_LB cost time %.2f\n", DROP_time);

    ui IDROP_LB = IDROP_base_LB();
    double IDROP_time = timer.elapsed() / 1000000.0;
    printf("IDROP_base_LB cost time %.2f\n", IDROP_time);

    ui mc_DROP_LB = kclique_DROP();
    double mc_DROP_time = timer.elapsed() / 1000000.0;
    printf("kclique_DROP cost time %.2f\n", mc_DROP_time);

    FILE *fp = fopen(output_file.c_str(), "a");
    if (fp == NULL) {
        printf("Error: Cannot open file %s for writing\n", output_file.c_str());
        return ;
    }
    fprintf(fp, "k2_base_LB cost time %.2f\n", k2_time);
    fprintf(fp, "k2_base_LB size: %u\n", k2_LB);
    fprintf(fp, "DROP_base_LB cost time %.2f\n", DROP_time - k2_time);
    fprintf(fp, "DROP_base_LB size: %u\n", DROP_LB);
    fprintf(fp, "IDROP_base cost time %.2f\n", IDROP_time - DROP_time);
    fprintf(fp, "IDROP_base size: %u\n", IDROP_LB);
    fprintf(fp, "kclique_DROP cost time %.2f\n", mc_DROP_time - IDROP_time);
    fprintf(fp, "kclique_DROP size: %u\n", mc_DROP_LB);

    fclose(fp);
}

void Graph::init_kedge(){
    double timestamp1 = timer.elapsed() / 1000000.0;
    for(ui i = 0; i < n; i++){
        deleted[i] = 0;
    }
    long long sum_kedge = 0;
    
    for(ui i = 0; i < n; i++){
        if(i%100 == 0){
            if(timer.elapsed() / 1000000.0 > time_limit_seconds){
                printf("init kedge Time out\n");
                time_out = true;
                break;
            }
        }
        k_nb[i].clear();
        ui cnt = extract_k_neighbor_and_store(i, K, ids, rid);
        for(ui j = 1; j< cnt; j++){
            k_nb[i].push_back(ids[j]);
        }
        
        kdegree[i] = cnt - 1;
        assert(kdegree[i] < n && kdegree[i] == k_nb[i].size());
        sum_kedge += kdegree[i];
        
    }
    //printf("kedge num %lld %ld \n", sum_kedge , kedge_count);
    
    double timestamp2 = timer.elapsed() / 1000000.0;
    printf("init kedge cost time %.2f\n", timestamp2 - timestamp1);
}

void Graph::degen(){
    for(ui i = 0;i < n;i++){
        ids[i] = rid[i] = i;
        degeneracy[i] = n + 1;
    }
    s_heap->init(n,n-1,ids,kdegree);
    ui max_core = 0;
    for(ui i = 0;i < n;i++){
        ui u,key;
        s_heap->pop_min(u,key);
        assert(u < n);
        max_core = max(max_core,key);
        degeneracy[u] = key;
        degeneracy_order[i] = u;
        degeneracy_order_pos[u] = i;
        for(ui j = 0;j < k_nb[u].size();j++){
            ui v = k_nb[u][j];
            if(degeneracy[v] == n + 1){
                s_heap->decrement(v,1);
            }
        }
    }
    for(ui i = 0;i < n;i++){
        if(degeneracy[degeneracy_order[i]] == n - i - 1){
            ids_n = n - i;
            for(ui j = i;j < n;j++){
                ids[j - i] = degeneracy_order[j];
                rid[degeneracy_order[j]] = j - i;
            }
            break;
        }
    }
}

ui Graph::kclique_DROP(){
    init_kedge();
    degen();
    printf("degen  %u\n", ids_n);
    ui kc_DROP_LB = DROP_array(ids_n,ids,rid);
    if(kc_DROP_LB > best_solution_size){
        best_solution_size = kc_DROP_LB;
        for(ui i = 0;i < kc_DROP_LB;i++){
            best_solution[i] = ids[i];
        }
    }
    printf("kclique_DROP size %u\n", kc_DROP_LB);
    return kc_DROP_LB;
}


void Graph::new_DRM(ui _LB, bool report){
    double beginTime = timer.elapsed() / 1000000.0;
    ui LB = _LB;
    if(_LB == 0)LB = best_solution_size;
    ids_n = n;
    ui max_degree = 0;
    for(ui i = 0;i < n;i++){
        ids[i] = rid[i] = i;
        if(degree[i] > max_degree){
            max_degree = degree[i];
        }
    }
    ui *degree_bucket = new ui[max_degree + 2];
    for(ui i = 0;i <= max_degree;i++){
        degree_bucket[i] = 0;
    }
    for(ui i = 0;i < n;i++){
        degree_bucket[degree[i]]++;
    }
    ui pt = 0;
    for(ui i = 0;i <= max_degree;i++){
        ui tmp = degree_bucket[i];
        degree_bucket[i] = pt;
        pt += tmp;
    }
    for(ui i = 0;i < n;i++){
        ui pos = degree_bucket[degree[i]]++;
        ids[pos] = i;
        rid[i] = pos;
    }
    delete[] degree_bucket;

    ui *t_ids = new ui[n];
    ui *t_que = new ui[n];
    bool *is_in_que = new bool[n];
    memset(is_in_que, false, sizeof(bool) * n);
    std::uint64_t cache_entries = 0;
    std::uint64_t peak_cache_entries = 0;
    std::uint64_t cache_capacity_bytes = 0;
    std::uint64_t peak_cache_capacity_bytes = 0;
    std::uint64_t skipped_cache_centers = 0;
    std::uint64_t skipped_cache_entries = 0;
    bool cache_budget_reached = false;
    std::uint64_t kdegree_underflow_prevented = 0;
    auto decrement_kdegree = [&](ui w) {
        if(kdegree[w] == 0) {
            // A reverse-cache entry must never decrement a live center below
            // zero.  Recover with the largest possible upper bound so the
            // reduction becomes weaker instead of deleting the center.
            kdegree[w] = static_cast<ui>(n - 1);
            kdegree_underflow_prevented++;
            return false;
        }
        kdegree[w]--;
        return true;
    };
    auto release_cache_bucket = [&](ui v) {
        cache_entries -= static_cast<std::uint64_t>(k_nb[v].size());
        cache_capacity_bytes -= static_cast<std::uint64_t>(k_nb[v].capacity()) * sizeof(ui);
        vector<ui>().swap(k_nb[v]);
    };
    for(ui i = 0;i < n;i++){
        kdegree[i] = 0;
        deleted[i] = 0;
        vector<ui>().swap(k_nb[i]);
    }
    
    for(ui i = 0;i < n;i++){
        if(time_limit_reached("MRM")) break;
        ui u = ids[i];
        if(deleted[u] == 1) continue;
        ui cnt = extract_k_neighbor_and_store(u,K,t_ids,t_que);
        kdegree[u] = cnt - 1;
        if(cnt > LB){
            for(ui j = 1;j < cnt;j++){
                if(j != 0 && (j & 4095) == 0 && time_limit_reached("MRM")) break;
                ui v = t_ids[j];
                if(k_nb[v].size() == k_nb[v].capacity()) {
                    const size_t old_capacity = k_nb[v].capacity();
                    size_t new_capacity = old_capacity == 0 ? 1 : old_capacity * 2;
                    if(new_capacity < old_capacity || new_capacity > k_nb[v].max_size()) {
                        new_capacity = k_nb[v].max_size();
                    }
                    const std::uint64_t added_bytes =
                            static_cast<std::uint64_t>(new_capacity - old_capacity) * sizeof(ui);
                    if(mrm_cache_budget_bytes != 0
                            && (cache_capacity_bytes >= mrm_cache_budget_bytes
                                || added_bytes > mrm_cache_budget_bytes - cache_capacity_bytes)) {
                        cache_budget_reached = true;
                        skipped_cache_centers++;
                        skipped_cache_entries += cnt - j;
                        break;
                    }
                    try {
                        k_nb[v].reserve(new_capacity);
                    } catch(const std::bad_alloc &) {
                        cache_budget_reached = true;
                        skipped_cache_centers++;
                        skipped_cache_entries += cnt - j;
                        break;
                    }
                    cache_capacity_bytes +=
                            static_cast<std::uint64_t>(k_nb[v].capacity() - old_capacity) * sizeof(ui);
                    peak_cache_capacity_bytes = max(peak_cache_capacity_bytes, cache_capacity_bytes);
                }
                k_nb[v].push_back(u);
                cache_entries++;
                peak_cache_entries = max(peak_cache_entries, cache_entries);
            }
            if(time_out) break;
            if(cache_budget_reached) break;
            continue;
        }
        ui qn = 0;
        t_que[qn++] = u;
        is_in_que[u] = true;
        while(qn > 0){
            if(time_limit_reached("MRM")) break;
            ui v = t_que[--qn];
            assert(deleted[v] == 0);
            //deleted[v] = 1;
            remove_vertex(v);
            is_in_que[v] = false;
            for(ui j = 0;j < k_nb[v].size();j++){
                if(j != 0 && (j & 4095) == 0 && time_limit_reached("MRM")) break;
                ui w = k_nb[v][j];
                if(deleted[w] == 1||is_in_que[w] == true) continue;
                if(!decrement_kdegree(w)) continue;
                if(kdegree[w] + 1 <= LB && is_in_que[w] == false){
                    t_que[qn++] = w;
                    is_in_que[w] = true;
                }
            }
            if(time_out) break;
            release_cache_bucket(v);
        }
        if(time_out) break;
    }


    ui fallback_drm_start_remaining = 0;
    for(ui i = 0; i < n; i++) {
        if(!deleted[i]) fallback_drm_start_remaining++;
    }
    
    delete[] t_ids;
    delete[] t_que;
    delete[] is_in_que;
    for(ui i = 0;i < n;i++){
        release_cache_bucket(i);
    }
    // Re-check the global cutoff after releasing a potentially large reverse
    // cache so that DRM is not started after cleanup has consumed the budget.
    bool fallback_drm_ran = cache_budget_reached
            && !time_limit_reached("MRM fallback DRM");
    bool fallback_drm_completed = false;
    double fallback_drm_prefix_time = cache_budget_reached
            ? timer.elapsed() / 1000000.0 - beginTime
            : 0.0;
    double fallback_drm_time = 0.0;
    if(fallback_drm_ran) {
        // Persist the handoff before entering DRM.  If a wrapper has to kill a
        // long DRM traversal, the result file still records that the cache
        // limit was hit and how much of the cutoff remained at the handoff.
        FILE *fallback_fp = fopen(output_file.c_str(), "a");
        if(fallback_fp != nullptr) {
            fprintf(fallback_fp, "MRM cache budget bytes: %llu\n",
                    static_cast<unsigned long long>(mrm_cache_budget_bytes));
            fprintf(fallback_fp, "MRM cache peak entries: %llu\n",
                    static_cast<unsigned long long>(peak_cache_entries));
            fprintf(fallback_fp, "MRM cache peak capacity bytes: %llu\n",
                    static_cast<unsigned long long>(peak_cache_capacity_bytes));
            fprintf(fallback_fp, "MRM cache budget reached: 1\n");
            fprintf(fallback_fp, "MRM cache skipped centers: %llu\n",
                    static_cast<unsigned long long>(skipped_cache_centers));
            fprintf(fallback_fp, "MRM cache skipped entries: %llu\n",
                    static_cast<unsigned long long>(skipped_cache_entries));
            fprintf(fallback_fp, "MRM kdegree underflow prevented: %llu\n",
                    static_cast<unsigned long long>(kdegree_underflow_prevented));
            fprintf(fallback_fp, "MRM fallback DRM started: 1\n");
            fprintf(fallback_fp, "MRM fallback DRM start remaining: %u\n",
                    fallback_drm_start_remaining);
            fprintf(fallback_fp, "MRM fallback DRM prefix time: %.2f\n",
                    fallback_drm_prefix_time);
            fflush(fallback_fp);
            fclose(fallback_fp);
        }
        printf("MRM fallback DRM begin, current remain %u\n", fallback_drm_start_remaining);
        fflush(stdout);
        const double fallback_begin = timer.elapsed() / 1000000.0;
        DRM(LB, false, false);
        fallback_drm_time = timer.elapsed() / 1000000.0 - fallback_begin;
        fallback_drm_completed = !time_out
                && timer.elapsed() / 1000000.0 < time_limit_seconds;
    }
    ui result_size = 0;
    for(ui i = 0; i < n; i++) {
        if(!deleted[i]) result_size++;
    }
    printf("MRM cache budget bytes %llu, peak entries %llu, peak capacity bytes %llu, budget reached %u\n",
           static_cast<unsigned long long>(mrm_cache_budget_bytes),
           static_cast<unsigned long long>(peak_cache_entries),
           static_cast<unsigned long long>(peak_cache_capacity_bytes),
           cache_budget_reached ? 1U : 0U);
    printf("MRM cache skipped centers %llu, skipped entries %llu\n",
           static_cast<unsigned long long>(skipped_cache_centers),
           static_cast<unsigned long long>(skipped_cache_entries));
    printf("MRM kdegree underflow prevented %llu\n",
           static_cast<unsigned long long>(kdegree_underflow_prevented));
    printf("MRM fallback DRM %u, completed %u, start remain %u, final remain %u, prefix time %.2f, time %.2f\n",
           fallback_drm_ran ? 1U : 0U, fallback_drm_completed ? 1U : 0U,
           fallback_drm_start_remaining, result_size,
           fallback_drm_prefix_time, fallback_drm_time);
    FILE *cache_fp = fopen(output_file.c_str(), "a");
    if(cache_fp != nullptr) {
        fprintf(cache_fp, "MRM cache budget bytes: %llu\n",
                static_cast<unsigned long long>(mrm_cache_budget_bytes));
        fprintf(cache_fp, "MRM cache peak entries: %llu\n",
                static_cast<unsigned long long>(peak_cache_entries));
        fprintf(cache_fp, "MRM cache peak capacity bytes: %llu\n",
                static_cast<unsigned long long>(peak_cache_capacity_bytes));
        fprintf(cache_fp, "MRM cache budget reached: %u\n", cache_budget_reached ? 1U : 0U);
        fprintf(cache_fp, "MRM cache skipped centers: %llu\n",
                static_cast<unsigned long long>(skipped_cache_centers));
        fprintf(cache_fp, "MRM cache skipped entries: %llu\n",
                static_cast<unsigned long long>(skipped_cache_entries));
        fprintf(cache_fp, "MRM kdegree underflow prevented: %llu\n",
                static_cast<unsigned long long>(kdegree_underflow_prevented));
        fprintf(cache_fp, "MRM fallback DRM: %u\n", fallback_drm_ran ? 1U : 0U);
        fprintf(cache_fp, "MRM fallback DRM completed: %u\n",
                fallback_drm_completed ? 1U : 0U);
        fprintf(cache_fp, "MRM fallback DRM start remaining: %u\n",
                fallback_drm_start_remaining);
        fprintf(cache_fp, "MRM fallback DRM final remaining: %u\n", result_size);
        fprintf(cache_fp, "MRM fallback DRM prefix time: %.2f\n",
                fallback_drm_prefix_time);
        fprintf(cache_fp, "MRM fallback DRM time: %.2f\n", fallback_drm_time);
        fclose(cache_fp);
    }
    if(result_size <= LB)result_size = 0;
    if(time_out){
        result_size = n;
    }
    if(report) {
        printf("new DRM size %u\n", result_size);
        printf("cut vertex %llu\n", n - result_size);

        FILE *fp = fopen(output_file.c_str(), "a");
        fprintf(fp, "new DRM remain size %u\n", result_size);
        fprintf(fp, "new DRM cut vertex %llu\n", n - result_size);
        fprintf(fp, "new DRM cost time %.2f\n", timer.elapsed() / 1000000.0 - beginTime);
        fclose(fp);
    }
}

void Graph::hybrid_MRM(ui _LB, bool report){
    double beginTime = timer.elapsed() / 1000000.0;
    ui LB = _LB;
    if(_LB == 0) LB = best_solution_size;
    ids_n = n;
    ui max_degree = 0;
    for(ui i = 0; i < n; i++) {
        ids[i] = rid[i] = i;
        max_degree = max(max_degree, degree[i]);
    }

    ui *degree_bucket = new ui[max_degree + 2];
    fill(degree_bucket, degree_bucket + max_degree + 2, 0);
    for(ui i = 0; i < n; i++) degree_bucket[degree[i]]++;
    ui pt = 0;
    for(ui i = 0; i <= max_degree; i++) {
        ui tmp = degree_bucket[i];
        degree_bucket[i] = pt;
        pt += tmp;
    }
    for(ui i = 0; i < n; i++) {
        ui pos = degree_bucket[degree[i]]++;
        ids[pos] = i;
        rid[i] = pos;
    }
    delete[] degree_bucket;

    ui *t_ids = new ui[n];
    ui *t_aux = new ui[n];
    bool *is_in_que = new bool[n];
    bool *processed = new bool[n];
    bool *cache_complete = new bool[n];
    memset(is_in_que, false, sizeof(bool) * n);
    memset(processed, false, sizeof(bool) * n);
    memset(cache_complete, false, sizeof(bool) * n);

    std::uint64_t cache_entries = 0;
    std::uint64_t peak_cache_entries = 0;
    std::uint64_t cache_capacity_bytes = 0;
    std::uint64_t peak_cache_capacity_bytes = 0;
    std::uint64_t skipped_cache_centers = 0;
    std::uint64_t skipped_cache_entries = 0;
    std::uint64_t kdegree_underflow_prevented = 0;
    std::uint64_t dependency_updates = 0;
    std::uint64_t direct_ball_updates = 0;
    std::uint64_t queue_pushes = 0;
    std::uint64_t queue_rechecks = 0;
    std::uint64_t queue_recheck_rejected = 0;
    bool cache_frozen = false;
    ui freeze_order = static_cast<ui>(n);
    ui freeze_vertex = static_cast<ui>(n);
    string freeze_reason = "not-reached";
    double freeze_time = 0.0;

    auto decrement_kdegree = [&](ui w) {
        if(kdegree[w] == 0) {
            // Keep the value conservative if bookkeeping ever tries to cross
            // zero.  A larger upper bound can only weaken the reduction.
            kdegree[w] = static_cast<ui>(n - 1);
            kdegree_underflow_prevented++;
            return false;
        }
        kdegree[w]--;
        return true;
    };
    auto release_cache_bucket = [&](ui v) {
        cache_entries -= static_cast<std::uint64_t>(k_nb[v].size());
        cache_capacity_bytes -= static_cast<std::uint64_t>(k_nb[v].capacity()) * sizeof(ui);
        vector<ui>().swap(k_nb[v]);
    };

    for(ui i = 0; i < n; i++) {
        kdegree[i] = 0;
        deleted[i] = 0;
        vector<ui>().swap(k_nb[i]);
    }

    ui queue_size = 0;
    auto enqueue_if_eligible = [&](ui w) {
        if(deleted[w] || is_in_que[w] || !processed[w]) return;
        if(kdegree[w] + 1 > LB) return;
        assert(queue_size < n);
        que[queue_size++] = w;
        is_in_que[w] = true;
        queue_pushes++;
    };

    // Once the cache is frozen, complete prefix centers are updated only by
    // reverse dependencies.  The wall center and suffix centers are updated
    // only through the exact current K-ball.  The two sets are disjoint, so a
    // single vertex deletion can never decrement one center twice.
    auto notify_hybrid_deletion = [&](ui v, ui *ball, ui ball_size) {
        for(ui j = 0; j < k_nb[v].size(); j++) {
            ui w = k_nb[v][j];
            if(deleted[w] || is_in_que[w] || !processed[w] || !cache_complete[w]) continue;
            if(!decrement_kdegree(w)) continue;
            dependency_updates++;
            enqueue_if_eligible(w);
        }
        for(ui j = 1; j < ball_size; j++) {
            ui w = ball[j];
            if(deleted[w] || is_in_que[w] || !processed[w] || cache_complete[w]) continue;
            if(!decrement_kdegree(w)) continue;
            direct_ball_updates++;
            enqueue_if_eligible(w);
        }
        release_cache_bucket(v);
    };

    for(ui i = 0; i < n; i++) {
        if(time_limit_reached("HMRM")) break;
        ui u = ids[i];
        if(deleted[u]) continue;

        ui cnt = extract_k_neighbor_and_store(u, K, t_ids, t_aux);
        kdegree[u] = cnt - 1;
        processed[u] = true;

        if(cnt > LB) {
            if(cache_frozen) {
                skipped_cache_centers++;
                skipped_cache_entries += cnt - 1;
                continue;
            }

            ui inserted = 0;
            for(ui j = 1; j < cnt; j++) {
                if((j & 4095U) == 0 && time_limit_reached("HMRM")) break;
                ui v = t_ids[j];
                if(k_nb[v].size() == k_nb[v].capacity()) {
                    const size_t old_capacity = k_nb[v].capacity();
                    size_t new_capacity = old_capacity == 0 ? 1 : old_capacity * 2;
                    if(new_capacity < old_capacity || new_capacity > k_nb[v].max_size()) {
                        new_capacity = k_nb[v].max_size();
                    }
                    const std::uint64_t added_bytes =
                            static_cast<std::uint64_t>(new_capacity - old_capacity) * sizeof(ui);
                    if(mrm_cache_budget_bytes != 0
                            && (cache_capacity_bytes >= mrm_cache_budget_bytes
                                || added_bytes > mrm_cache_budget_bytes - cache_capacity_bytes)) {
                        cache_frozen = true;
                        freeze_reason = "capacity-budget";
                        freeze_order = i;
                        freeze_vertex = u;
                        freeze_time = timer.elapsed() / 1000000.0 - beginTime;
                        break;
                    }
                    try {
                        k_nb[v].reserve(new_capacity);
                    } catch(const std::bad_alloc &) {
                        cache_frozen = true;
                        freeze_reason = "bad-alloc";
                        freeze_order = i;
                        freeze_vertex = u;
                        freeze_time = timer.elapsed() / 1000000.0 - beginTime;
                        break;
                    }
                    cache_capacity_bytes +=
                            static_cast<std::uint64_t>(k_nb[v].capacity() - old_capacity) * sizeof(ui);
                    peak_cache_capacity_bytes = max(peak_cache_capacity_bytes, cache_capacity_bytes);
                }
                k_nb[v].push_back(u);
                inserted++;
                cache_entries++;
                peak_cache_entries = max(peak_cache_entries, cache_entries);
            }
            if(time_out) break;
            if(cache_frozen) {
                // The wall center has only a partial reverse index.  Remove its
                // entries and classify it with the direct-update suffix.
                for(ui j = 1; j <= inserted; j++) {
                    ui v = t_ids[j];
                    assert(!k_nb[v].empty() && k_nb[v].back() == u);
                    k_nb[v].pop_back();
                    cache_entries--;
                }
                cache_complete[u] = false;
                skipped_cache_centers++;
                skipped_cache_entries += cnt - 1;
                continue;
            }
            cache_complete[u] = true;
            continue;
        }

        if(!cache_frozen) {
            // Preserve normal MRM behavior before the budget wall: reverse
            // dependencies can drive immediate recursive deletions.
            ui stack_size = 0;
            t_aux[stack_size++] = u;
            is_in_que[u] = true;
            while(stack_size > 0) {
                if(time_limit_reached("HMRM")) break;
                ui v = t_aux[--stack_size];
                if(deleted[v]) continue;
                remove_vertex(v);
                is_in_que[v] = false;
                for(ui j = 0; j < k_nb[v].size(); j++) {
                    if((j & 4095U) == 0 && time_limit_reached("HMRM")) break;
                    ui w = k_nb[v][j];
                    if(deleted[w] || is_in_que[w]) continue;
                    if(!decrement_kdegree(w)) continue;
                    if(kdegree[w] + 1 <= LB) {
                        assert(stack_size < n);
                        t_aux[stack_size++] = w;
                        is_in_que[w] = true;
                    }
                }
                if(time_out) break;
                release_cache_bucket(v);
            }
            if(time_out) break;
        } else {
            // The current exact ball already proves u cannot improve LB.  It is
            // safe to delete u now; only affected older centers are deferred.
            remove_vertex(u);
            notify_hybrid_deletion(u, t_ids, cnt);
        }
    }

    if(cache_frozen && !time_out) {
        // Be defensive about any center that crossed the threshold before it
        // was explicitly queued, then drain the queue with DRM-style exact
        // rechecks.  Rejected centers switch permanently to direct updates.
        for(ui i = 0; i < n; i++) {
            if(!deleted[i]) enqueue_if_eligible(i);
        }
        while(queue_size > 0) {
            if(time_limit_reached("HMRM queue")) break;
            ui v = que[--queue_size];
            if(deleted[v]) continue;
            is_in_que[v] = false;
            ui cnt = extract_k_neighbor_and_store(v, K, t_ids, t_aux);
            queue_rechecks++;
            if(cnt > LB) {
                kdegree[v] = cnt - 1;
                cache_complete[v] = false;
                queue_recheck_rejected++;
                continue;
            }
            remove_vertex(v);
            notify_hybrid_deletion(v, t_ids, cnt);
        }
    }

    ui result_size = 0;
    for(ui i = 0; i < n; i++) {
        if(!deleted[i]) result_size++;
    }
    delete[] t_ids;
    delete[] t_aux;
    delete[] is_in_que;
    delete[] processed;
    delete[] cache_complete;
    for(ui i = 0; i < n; i++) release_cache_bucket(i);
    const double total_time = timer.elapsed() / 1000000.0 - beginTime;
    const double tail_time = cache_frozen ? max(0.0, total_time - freeze_time) : 0.0;

    printf("MRM cache budget bytes %llu, peak entries %llu, peak capacity bytes %llu, budget reached %u\n",
           static_cast<unsigned long long>(mrm_cache_budget_bytes),
           static_cast<unsigned long long>(peak_cache_entries),
           static_cast<unsigned long long>(peak_cache_capacity_bytes),
           cache_frozen ? 1U : 0U);
    printf("MRM cache skipped centers %llu, skipped entries %llu\n",
           static_cast<unsigned long long>(skipped_cache_centers),
           static_cast<unsigned long long>(skipped_cache_entries));
    printf("MRM kdegree underflow prevented %llu\n",
           static_cast<unsigned long long>(kdegree_underflow_prevented));
    printf("HMRM cache frozen %u, reason %s, order %u, vertex %u\n",
           cache_frozen ? 1U : 0U, freeze_reason.c_str(), freeze_order, freeze_vertex);
    printf("HMRM prefix time %.2f, tail time %.2f\n", freeze_time, tail_time);
    printf("HMRM dependency updates %llu, direct ball updates %llu, queue pushes %llu, rechecks %llu, rejected %llu\n",
           static_cast<unsigned long long>(dependency_updates),
           static_cast<unsigned long long>(direct_ball_updates),
           static_cast<unsigned long long>(queue_pushes),
           static_cast<unsigned long long>(queue_rechecks),
           static_cast<unsigned long long>(queue_recheck_rejected));
    printf("HMRM final remain %u\n", result_size);

    FILE *audit_fp = fopen(output_file.c_str(), "a");
    if(audit_fp != nullptr) {
        fprintf(audit_fp, "MRM cache budget bytes: %llu\n",
                static_cast<unsigned long long>(mrm_cache_budget_bytes));
        fprintf(audit_fp, "MRM cache peak entries: %llu\n",
                static_cast<unsigned long long>(peak_cache_entries));
        fprintf(audit_fp, "MRM cache peak capacity bytes: %llu\n",
                static_cast<unsigned long long>(peak_cache_capacity_bytes));
        fprintf(audit_fp, "MRM cache budget reached: %u\n", cache_frozen ? 1U : 0U);
        fprintf(audit_fp, "MRM cache skipped centers: %llu\n",
                static_cast<unsigned long long>(skipped_cache_centers));
        fprintf(audit_fp, "MRM cache skipped entries: %llu\n",
                static_cast<unsigned long long>(skipped_cache_entries));
        fprintf(audit_fp, "MRM kdegree underflow prevented: %llu\n",
                static_cast<unsigned long long>(kdegree_underflow_prevented));
        fprintf(audit_fp, "MRM fallback DRM: 0\n");
        fprintf(audit_fp, "HMRM cache frozen: %u\n", cache_frozen ? 1U : 0U);
        fprintf(audit_fp, "HMRM cache freeze reason: %s\n", freeze_reason.c_str());
        fprintf(audit_fp, "HMRM cache freeze order: %u\n", freeze_order);
        fprintf(audit_fp, "HMRM cache freeze vertex: %u\n", freeze_vertex);
        fprintf(audit_fp, "HMRM prefix time: %.2f\n", freeze_time);
        fprintf(audit_fp, "HMRM tail time: %.2f\n", tail_time);
        fprintf(audit_fp, "HMRM dependency updates: %llu\n",
                static_cast<unsigned long long>(dependency_updates));
        fprintf(audit_fp, "HMRM direct ball updates: %llu\n",
                static_cast<unsigned long long>(direct_ball_updates));
        fprintf(audit_fp, "HMRM queue pushes: %llu\n",
                static_cast<unsigned long long>(queue_pushes));
        fprintf(audit_fp, "HMRM queue rechecks: %llu\n",
                static_cast<unsigned long long>(queue_rechecks));
        fprintf(audit_fp, "HMRM queue recheck rejected: %llu\n",
                static_cast<unsigned long long>(queue_recheck_rejected));
        fprintf(audit_fp, "HMRM final remaining: %u\n", result_size);
        fclose(audit_fp);
    }

    if(result_size <= LB) result_size = 0;
    if(time_out) result_size = n;
    if(report) {
        printf("hybrid MRM remain size %u\n", result_size);
        printf("cut vertex %llu\n", n - result_size);
        FILE *fp = fopen(output_file.c_str(), "a");
        fprintf(fp, "hybrid MRM remain size %u\n", result_size);
        fprintf(fp, "hybrid MRM cut vertex %llu\n", n - result_size);
        fprintf(fp, "hybrid MRM cost time %.2f\n", timer.elapsed() / 1000000.0 - beginTime);
        fclose(fp);
    }
}

void Graph::DRM(ui _LB, bool report, bool reset_deleted){
    double beginTime = timer.elapsed() / 1000000.0;
    ui LB = _LB;
    if(_LB == 0)LB = best_solution_size;
    ids_n = n;
    ui max_degree = 0;
    for(ui i = 0;i < n;i++){
        ids[i] = rid[i] = i;
        if(degree[i] > max_degree){
            max_degree = degree[i];
        }
    }
    ui *degree_bucket = new ui[max_degree + 2];
    for(ui i = 0;i <= max_degree;i++){
        degree_bucket[i] = 0;
    }
    for(ui i = 0;i < n;i++){
        degree_bucket[degree[i]]++;
    }
    ui pt = 0;
    for(ui i = 0;i <= max_degree;i++){
        ui tmp = degree_bucket[i];
        degree_bucket[i] = pt;
        pt += tmp;
    }
    for(ui i = 0;i < n;i++){
        ui u = i;
        ui pos = degree_bucket[degree[u]]++;
        ids[pos] = u;
        rid[u] = pos;
    }
    delete[] degree_bucket;

    ui *t_ids = new ui[n];
    ui *t_rid = new ui[n];
    bool *is_in_que = new bool[n];
    memset(is_in_que, false, sizeof(bool) * n);
    std::uint64_t kdegree_underflow_prevented = 0;
    std::uint64_t queue_recheck_rejected = 0;
    auto decrement_kdegree = [&](ui w) {
        if(kdegree[w] == 0) {
            // Avoid UINT_MAX followed by a wrapping "+ 1", which would make
            // the deletion test spuriously true.
            kdegree[w] = static_cast<ui>(n - 1);
            kdegree_underflow_prevented++;
            return false;
        }
        kdegree[w]--;
        return true;
    };
    for(ui i = 0;i < n;i++){
        if(reset_deleted) deleted[i] = 0;
        kdegree[i] = 0;
        k_nb[i].clear();
    }
    
    for(ui i = 0;i < n;i++){
        if(time_limit_reached("DRM")) break;
        ui u = ids[i];
        if(deleted[u] == 1) continue;
        ui cnt = extract_k_neighbor_and_store(u,K,t_ids,t_rid);
        kdegree[u] = cnt - 1;
        if(cnt > LB){
            continue;
        }
        deleted[u] = 1;
        for(ui j = 1;j < cnt;j++){
            ui v = t_ids[j];
            if(rid[v] >= i||deleted[v] == 1) continue;
            if(is_in_que[v] == true) continue;
            if(!decrement_kdegree(v)) continue;
            
        }
    }
    ui quecnt = 0;
    ui delete_num = 0;
    if(!time_out) {
        for(ui i = 0;i < n;i++){
            if(kdegree[i] + 1 <= LB && deleted[i] == 0) {
                que[quecnt++] = i;
                is_in_que[i] = true;
            }
            if(deleted[i] == 1){
                delete_num++;
            }
        }
    }
    
    while(quecnt > 0){
        if(time_limit_reached("DRM")) break;
        assert(quecnt < n);
        ui v = que[--quecnt];
        
        ui cnt = extract_k_neighbor_and_store(v,K,t_ids,t_rid);
        if(cnt > LB) {
            // DRM already pays for this exact BFS.  If the approximate
            // k-degree ever underestimates the live k-neighborhood, keep the
            // vertex and restart its upper bound instead of deleting it.
            kdegree[v] = cnt - 1;
            is_in_que[v] = false;
            queue_recheck_rejected++;
            continue;
        }
        for(ui i = 1;i < cnt;i++){
            if((i & 4095) == 0 && time_limit_reached("DRM")) break;
            ui w = t_ids[i];
            assert(w != v);
            if(deleted[w] == 1||is_in_que[w] == true) continue;
            if(!decrement_kdegree(w)) continue;
            if(kdegree[w] + 1 <= LB && is_in_que[w] == false){
                que[quecnt++] = w;
                is_in_que[w] = true;
            }
        }
        if(time_out) break;
        deleted[v] = 1;
    }
    ui result_size = 0;
    for(ui i = 0; i < n; i++) {
        if(!deleted[i]) {
            result_size++;
        }
    }
    delete[] t_ids;
    delete[] t_rid;
    delete[] is_in_que;
    printf("DRM kdegree underflow prevented %llu\n",
           static_cast<unsigned long long>(kdegree_underflow_prevented));
    printf("DRM queue recheck rejected %llu\n",
           static_cast<unsigned long long>(queue_recheck_rejected));
    FILE *audit_fp = fopen(output_file.c_str(), "a");
    if(audit_fp != nullptr) {
        fprintf(audit_fp, "DRM kdegree underflow prevented: %llu\n",
                static_cast<unsigned long long>(kdegree_underflow_prevented));
        fprintf(audit_fp, "DRM queue recheck rejected: %llu\n",
                static_cast<unsigned long long>(queue_recheck_rejected));
        fclose(audit_fp);
    }
    
    if(result_size <= LB)result_size = 0;
    if(time_out){
        result_size = n;
    }
    if(report) {
        printf("DRM remain size %u\n", result_size);
        printf("cut vertex %llu\n", n - result_size);
        FILE *fp = fopen(output_file.c_str(), "a");
        fprintf(fp, "old DRM remain size %u\n", result_size);
        fprintf(fp, "old DRM cut vertex %llu\n", n - result_size);
        fprintf(fp, "old DRM cost time %.2f\n", timer.elapsed() / 1000000.0 - beginTime);
        fclose(fp);
    }
}

void Graph::preprocess(){
    pp("new", "mrm", "preprocess");
}

void Graph::pp(const std::string &lb_method, const std::string &reduction_method, const std::string &mode, bool output_solution){
    time_out = false;
    bool run_exact = (mode == "exact");
    const char *bnb_branch_rule = bnb_options.branch_rule
            == BnbOptions::REDUCTION_AWARE
            ? "reduction-aware" : "min-kdegree";
    auto append_stage = [&](const char *stage) {
        printf("preprocess stage %s\n", stage);
        fflush(stdout);
        FILE *stage_fp = fopen(output_file.c_str(), "a");
        fprintf(stage_fp, "preprocess stage: %s\n", stage);
        fflush(stage_fp);
        fclose(stage_fp);
    };
    auto append_solution = [&](const char *label, const vector<ui> &solution) {
        if(!output_solution) return;
        vector<ui> ordered_solution(solution);
        sort(ordered_solution.begin(), ordered_solution.end());
        FILE *solution_fp = fopen(output_file.c_str(), "a");
        fprintf(solution_fp, "%s size: %lu\n", label, ordered_solution.size());
        fprintf(solution_fp, "%s0:", label);
        for(ui vertex : ordered_solution) fprintf(solution_fp, " %u", vertex);
        fprintf(solution_fp, "\n");
        fflush(solution_fp);
        fclose(solution_fp);
    };
    auto release_k_nb_storage = [&]() {
        for(ui i = 0;i < n;i++){
            vector<ui>().swap(k_nb[i]);
        }
    };
    best_solution_size = n > 0 ? 1 : 0;
    if(n > 0) best_solution[0] = 0;
    kclub.clear();
    for(ui i = 0;i < n;i++){
        deleted[i] = 0;
    }
    time_limit_reached("preprocess");

    lb_cache_peak_capacity_bytes = 0;
    lb_cache_cached_vertices = 0;
    lb_cache_budget_reached = false;
    lb_cache_allocation_failed = false;
    if(K >= 5 && K % 2 == 1) release_k_nb_storage();
    salb_seeds_retained = 0;
    salb_seeds_started = 0;

    lb_budget_seconds = 0.0;
    lb_budget_deadline_seconds = 0.0;
    lb_budget_stage_start_seconds = 0.0;
    lb_budget_reached = false;
    lb_budget_stop_reason = "not-applicable";
    lb_budget_predicted_remaining_seconds = 0.0;
    lb_budget_work_done = 0;
    lb_budget_work_total = 0;
    lb_base_size = 0;
    if(lb_method == "new" && K == 3) {
        const double remaining_time = max(0.0,
                time_limit_seconds - timer.elapsed() / 1000000.0);
        if(lb_budget_override_seconds >= 0.0) {
            lb_budget_seconds = lb_budget_override_seconds;
        } else {
            // No SALB-specific cap by default. The global solver cutoff still
            // applies and is copied into the stage deadline below.
            lb_budget_seconds = remaining_time;
        }
        lb_budget_stop_reason = "not-started";
    }

    FILE *begin_fp = fopen(output_file.c_str(), "a");
    fprintf(begin_fp, "preprocess mode: %s\n", mode.c_str());
    fprintf(begin_fp, "preprocess lb method: %s\n", lb_method.c_str());
    fprintf(begin_fp, "output solution: %u\n", output_solution ? 1 : 0);
    fprintf(begin_fp, "BnB forced closure: %u\n",
            bnb_options.forced_closure ? 1U : 0U);
    fprintf(begin_fp, "BnB conflict bound: %u\n",
            bnb_options.conflict_bound ? 1U : 0U);
    fprintf(begin_fp, "BnB branch rule: %s\n", bnb_branch_rule);
    fprintf(begin_fp, "BnB conflict gap threshold: %u\n",
            bnb_options.conflict_gap_threshold);
    fprintf(begin_fp, "BnB conflict scan budget: %llu\n",
            static_cast<unsigned long long>(bnb_options.conflict_scan_budget));
    fprintf(begin_fp, "BnB branch sample size: %u\n",
            bnb_options.branch_sample_size);
    fprintf(begin_fp, "preprocess stage: lb begin\n");
    fflush(begin_fp);
    fclose(begin_fp);
    printf("preprocess stage lb begin\n");
    fflush(stdout);

    double lb_begin = timer.elapsed() / 1000000.0;
    ui LB = 0;
    try {
        if(lb_method == "old") {
            LB = odd_k_LB(false);
        } else {
            LB = new_odd_k_LB(false);
        }
    } catch(const std::bad_alloc &) {
        if(K < 5 || K % 2 == 0) throw;
        lb_cache_allocation_failed = true;
        LB = best_solution_size;
    }
    if(lb_cache_budget_reached || lb_cache_allocation_failed) release_k_nb_storage();
    double lb_time = timer.elapsed() / 1000000.0 - lb_begin;
    time_limit_reached("preprocess");
    if(lb_method != "new" || K != 3) {
        lb_base_size = LB;
    } else if(time_out && lb_budget_stop_reason == "not-started") {
        lb_budget_stop_reason = "global-timeout";
    }

    FILE *lb_fp = fopen(output_file.c_str(), "a");
    fprintf(lb_fp, "preprocess lb size: %u\n", LB);
    fprintf(lb_fp, "preprocess lb time: %.2f\n", lb_time);
    fprintf(lb_fp, "preprocess salb seed limit: %u\n", salb_seed_limit);
    fprintf(lb_fp, "preprocess salb seeds retained: %u\n", salb_seeds_retained);
    fprintf(lb_fp, "preprocess salb seeds started: %u\n", salb_seeds_started);
    fprintf(lb_fp, "preprocess lb cache budget bytes: %llu\n",
            static_cast<unsigned long long>(lb_cache_budget_bytes));
    fprintf(lb_fp, "preprocess lb cache peak capacity bytes: %llu\n",
            static_cast<unsigned long long>(lb_cache_peak_capacity_bytes));
    fprintf(lb_fp, "preprocess lb cache cached vertices: %u\n", lb_cache_cached_vertices);
    fprintf(lb_fp, "preprocess lb cache budget reached: %u\n", lb_cache_budget_reached ? 1U : 0U);
    fprintf(lb_fp, "preprocess lb cache allocation failed: %u\n", lb_cache_allocation_failed ? 1U : 0U);
    fprintf(lb_fp, "preprocess lb base size: %u\n", lb_base_size);
    fprintf(lb_fp, "preprocess lb budget mode: %s\n",
            lb_budget_override_seconds >= 0.0 ? "override" : "global-only");
    fprintf(lb_fp, "preprocess lb budget seconds: %.2f\n", lb_budget_seconds);
    fprintf(lb_fp, "preprocess lb budget reached: %u\n", lb_budget_reached ? 1U : 0U);
    fprintf(lb_fp, "preprocess lb budget stop reason: %s\n", lb_budget_stop_reason.c_str());
    fprintf(lb_fp, "preprocess lb predicted remaining: %.2f\n",
            lb_budget_predicted_remaining_seconds);
    fprintf(lb_fp, "preprocess lb work done: %llu\n",
            static_cast<unsigned long long>(lb_budget_work_done));
    fprintf(lb_fp, "preprocess lb work total: %llu\n",
            static_cast<unsigned long long>(lb_budget_work_total));
    fprintf(lb_fp, "preprocess reduction method: %s\n", reduction_method.c_str());
    fprintf(lb_fp, "preprocess stage: reduction begin\n");
    fflush(lb_fp);
    fclose(lb_fp);
    printf("preprocess stage lb end size %u time %.2f\n", LB, lb_time);
    printf("preprocess lb cache budget %llu peak %llu cached %u reached %u allocation_failed %u\n",
           static_cast<unsigned long long>(lb_cache_budget_bytes),
           static_cast<unsigned long long>(lb_cache_peak_capacity_bytes),
           lb_cache_cached_vertices, lb_cache_budget_reached ? 1U : 0U,
           lb_cache_allocation_failed ? 1U : 0U);
    printf("preprocess lb base %u budget %.2f reached %u reason %s work %llu/%llu predicted remaining %.2f\n",
           lb_base_size, lb_budget_seconds, lb_budget_reached ? 1U : 0U,
           lb_budget_stop_reason.c_str(),
           static_cast<unsigned long long>(lb_budget_work_done),
           static_cast<unsigned long long>(lb_budget_work_total),
           lb_budget_predicted_remaining_seconds);
    printf("preprocess stage reduction begin\n");
    fflush(stdout);

    kclub.clear();
    for(ui i = 0;i < best_solution_size;i++){
        kclub.push_back(best_solution[i]);
    }
    append_solution("preprocess lb solution", kclub);
    release_k_nb_storage();
    time_limit_reached("preprocess");

    for(ui i = 0;i < n;i++){
        deleted[i] = 0;
    }
    time_limit_reached("preprocess");

    double reduction_time = 0.0;
    if(!time_out && reduction_method != "none") {
        double reduction_begin = timer.elapsed() / 1000000.0;
        if(reduction_method == "drm") {
            DRM(LB, false);
        } else if(reduction_method == "mrm") {
            new_DRM(LB, false);
        } else {
            hybrid_MRM(LB, false);
        }
        reduction_time = timer.elapsed() / 1000000.0 - reduction_begin;
        release_k_nb_storage();
        time_limit_reached("preprocess");
    }

    ui remaining = 0;
    ui cut_vertices = 0;
    for(ui i = 0;i < n;i++){
        if(deleted[i]) cut_vertices++;
        else remaining++;
    }
    time_limit_reached("preprocess");
    bool preprocess_optimal = (!time_out && remaining <= LB);

    printf("preprocess lb method %s size %u time %.2f\n", lb_method.c_str(), LB, lb_time);
    printf("preprocess reduction method %s remain %u cut vertex %u time %.2f\n",
           reduction_method.c_str(), remaining, cut_vertices, reduction_time);
    printf("preprocess optimal %u\n", preprocess_optimal ? 1 : 0);
    printf("preprocess only %u\n", run_exact ? 0 : 1);
    fflush(stdout);

    FILE *fp = fopen(output_file.c_str(), "a");
    fprintf(fp, "preprocess reduction remain: %u\n", remaining);
    fprintf(fp, "preprocess reduction cut vertex: %u\n", cut_vertices);
    fprintf(fp, "preprocess reduction time: %.2f\n", reduction_time);
    fprintf(fp, "preprocess optimal: %u\n", preprocess_optimal ? 1 : 0);
    fprintf(fp, "preprocess timeout: %u\n", time_out ? 1 : 0);
    fprintf(fp, "preprocess only: %u\n", run_exact ? 0 : 1);
    fprintf(fp, "preprocess stage: reduction end\n");
    fflush(fp);
    fclose(fp);

    if(!run_exact) {
        interrupt(preprocess_optimal, output_solution, kclub);
        return;
    }

    if(time_out || preprocess_optimal) {
        append_stage("exact end");
        FILE *exact_fp = fopen(output_file.c_str(), "a");
        fprintf(exact_fp, "PP size %lu, search 0 subgraph,max_subgraph 0\n", kclub.size());
        fprintf(exact_fp, "PP cost time %.2f\n", timer.elapsed() / 1000000.0);
        fprintf(exact_fp, "Exact: %u\n", (!time_out && preprocess_optimal) ? 1 : 0);
        fflush(exact_fp);
        fclose(exact_fp);
        printf("PP size %lu, search 0 subgraph\n", kclub.size());
        printf("cost time %.2f\n", timer.elapsed() / 1000000.0);
        fflush(stdout);
        interrupt(!time_out && preprocess_optimal, output_solution, kclub);
        return;
    }

    append_stage("exact begin");
    shrink_graph();
    time_limit_reached("PP");

    ui count = 0;
    ui max_subgraph = 0;
    ui pp_scan_vertices = 0;
    ui pp_skip_degree1 = 0;
    ui pp_skip_bound = 0;
    bool pp_memory_limited = false;
    bool kclub_uses_shrunk_ids = false;
    ui direct_kdn_searches = 0;
    ui sparse_outer_subgraphs = 0;
    ui direct_kdn_bad_alloc_fallbacks = 0;
    bool kdn_state_error = false;
    SparseOuterSolver::Stats sparse_stats;
    BnbStats dense_stats;
    auto accumulate_sparse_stats = [&](const SparseOuterSolver::Stats &stats) {
        sparse_stats.nodes += stats.nodes;
        sparse_stats.include_branches += stats.include_branches;
        sparse_stats.exclude_branches += stats.exclude_branches;
        sparse_stats.bound_prunes += stats.bound_prunes;
        sparse_stats.infeasible_prunes += stats.infeasible_prunes;
        sparse_stats.propagated_vertices += stats.propagated_vertices;
        sparse_stats.candidate_ball_prunes += stats.candidate_ball_prunes;
        sparse_stats.bfs_calls += stats.bfs_calls;
        sparse_stats.kdn_handoffs += stats.kdn_handoffs;
        sparse_stats.kdn_rejected_by_estimate += stats.kdn_rejected_by_estimate;
        sparse_stats.kdn_bad_alloc_fallbacks += stats.kdn_bad_alloc_fallbacks;
        sparse_stats.max_depth = max(sparse_stats.max_depth, stats.max_depth);
        sparse_stats.max_handoff_vertices = max(
                sparse_stats.max_handoff_vertices, stats.max_handoff_vertices);
    };
    double pp_order_begin = timer.elapsed() / 1000000.0;
    std::vector<ui> min_neighbor(remain_num, remain_num);
    std::vector<ui> subgraph_order(remain_num);
    std::vector<ui> one_hop_degree(remain_num, 0);
    std::vector<ui> unique_neighbor(remain_num, remain_num);
    std::vector<char> degree_one_represented(remain_num, 0);
    for(ui i = 0; i < remain_num && !time_out; i++) {
        if(time_limit_reached("PP")) break;
        one_hop_degree[i] = pend[i] - pstart[i];
        if(one_hop_degree[i] == 1) unique_neighbor[i] = edges[pstart[i]];
        ui cnt = extract_k_neighbor_and_store(i, K, ids, rid);
        degree[i] = cnt - 1;
        subgraph_order[i] = i;
        for(ui j = 1;j < cnt;j++) {
            if(ids[j] < min_neighbor[i]) min_neighbor[i] = ids[j];
        }
    }
    time_limit_reached("PP");
    if(!time_out) {
        if(degree_order != nullptr) {
            delete[] degree_order;
            degree_order = nullptr;
        }
        if(degree_rid != nullptr) {
            delete[] degree_rid;
            degree_rid = nullptr;
        }
        degree_order = new ui[remain_num + 1];
        degree_rid = new ui[remain_num + 1];
        std::sort(subgraph_order.begin(), subgraph_order.end(), [&](ui a, ui b) {
            if(degree[a] != degree[b]) return degree[a] < degree[b];
            if(min_neighbor[a] != min_neighbor[b]) return min_neighbor[a] < min_neighbor[b];
            return a < b;
        });
        time_limit_reached("PP");
        if(!time_out) {
            for(ui i = 0;i < remain_num;i++) {
                degree_order[i] = subgraph_order[i];
                degree_rid[degree_order[i]] = i;
            }
        }
    }
    double pp_order_time = timer.elapsed() / 1000000.0 - pp_order_begin;
    
    for(ui i = 0; i < remain_num && !time_out; i++) {
        if(time_limit_reached("PP")) break;
        ui u = degree_order[i];
        if(deleted[u] == 0){
            pp_scan_vertices++;
            if(one_hop_degree[u] == 1 && unique_neighbor[u] < remain_num
                    && degree_one_represented[unique_neighbor[u]]
                    && (K > 1 || kclub.size() >= 2)) {
                pp_skip_degree1++;
                remove_vertex(u);
                continue;
            }
            ui cnt = extract_k_neighbor_and_store(u,K,ids,rid);
            if(cnt <= kclub.size()){
                pp_skip_bound++;
                remove_vertex(u);
                if(one_hop_degree[u] == 1 && unique_neighbor[u] < remain_num) {
                    degree_one_represented[unique_neighbor[u]] = 1;
                }
                continue;
            }
            count++;
            max_subgraph = max(max_subgraph,cnt);
            bool solver_time_out = false;
            try {
                vector< pair<ui,ui> > tmp;
                vertex_to_edge(cnt,ids,rid,tmp);
                if(time_limit_reached("PP")) break;
                double remaining_time = time_limit_seconds - timer.elapsed() / 1000000.0;
                if(remaining_time <= 0.0 || time_limit_reached("PP")) break;
                size_t incumbent_size = kclub.size();
                const bool matrix_fits = kdn_matrix_budget_bytes == 0
                        || kDN::estimate_matrix_bytes(cnt) <= kdn_matrix_budget_bytes;
                bool use_sparse_outer = !matrix_fits;
                if(matrix_fits) {
                    try {
                        BnbSolver solver(cnt,K,tmp,remaining_time, bnb_options);
                        // ids contains the complete current K-ball of ids[0].
                        // Its induced graph therefore preserves every
                        // root-to-candidate path of length at most K.
                        solver.kclub(ids,kclub,1,true);
                        dense_stats.merge(solver.stats);
                        solver_time_out = solver.time_out;
                        direct_kdn_searches++;
                    } catch(const std::bad_alloc &) {
                        use_sparse_outer = true;
                        direct_kdn_bad_alloc_fallbacks++;
                    }
                }
                if(use_sparse_outer && !solver_time_out) {
                    sparse_outer_subgraphs++;
                    ui initial_kdn_limit = std::numeric_limits<ui>::max();
                    if(matrix_fits) {
                        initial_kdn_limit = static_cast<ui>(
                                (static_cast<std::uint64_t>(cnt) * 9ULL) / 10ULL);
                    }
                    SparseOuterSolver sparse_solver(cnt, K, tmp, ids,
                            kdn_matrix_budget_bytes, &timer, time_limit_seconds,
                            &time_out, initial_kdn_limit, bnb_options);
                    sparse_solver.solve(kclub);
                    accumulate_sparse_stats(sparse_solver.stats);
                    dense_stats.merge(sparse_solver.dense_stats);
                    solver_time_out = time_out;
                }
                if(kclub.size() > incumbent_size) kclub_uses_shrunk_ids = true;
            } catch(const std::bad_alloc &) {
                pp_memory_limited = true;
                printf("PP memory limited\n");
                fflush(stdout);
                break;
            } catch(const KdnStateError &error) {
                kdn_state_error = true;
                printf("kDN state error, exact search stopped: %s\n", error.what());
                fflush(stdout);
                break;
            }
            if(solver_time_out) {
                time_out = true;
                break;
            }
            
            remove_vertex(u);
            if(one_hop_degree[u] == 1 && unique_neighbor[u] < remain_num) {
                degree_one_represented[unique_neighbor[u]] = 1;
            }
        }
    }
    printf("PP size %lu, search %u subgraph\n", kclub.size(),count);
    printf("PP scan vertices %u, skip_degree1 %u, skip_bound %u, order_time %.2f\n",
           pp_scan_vertices, pp_skip_degree1, pp_skip_bound, pp_order_time);
    printf("Sparse outer nodes %llu, include %llu, exclude %llu, bound_prune %llu, infeasible_prune %llu\n",
           static_cast<unsigned long long>(sparse_stats.nodes),
           static_cast<unsigned long long>(sparse_stats.include_branches),
           static_cast<unsigned long long>(sparse_stats.exclude_branches),
           static_cast<unsigned long long>(sparse_stats.bound_prunes),
           static_cast<unsigned long long>(sparse_stats.infeasible_prunes));
    printf("Exact backend direct_kdn %u, sparse_subgraphs %u, direct_kdn_bad_alloc %u, kdn_state_error %u\n",
           direct_kdn_searches, sparse_outer_subgraphs,
           direct_kdn_bad_alloc_fallbacks, kdn_state_error ? 1U : 0U);
    printf("Sparse outer bfs %llu, propagated %llu, max_depth %u, kdn_handoffs %llu, kdn_rejected %llu, kdn_bad_alloc %llu, max_handoff %u\n",
           static_cast<unsigned long long>(sparse_stats.bfs_calls),
           static_cast<unsigned long long>(sparse_stats.propagated_vertices),
           sparse_stats.max_depth,
           static_cast<unsigned long long>(sparse_stats.kdn_handoffs),
           static_cast<unsigned long long>(sparse_stats.kdn_rejected_by_estimate),
           static_cast<unsigned long long>(sparse_stats.kdn_bad_alloc_fallbacks),
           sparse_stats.max_handoff_vertices);
    printf("Sparse outer candidate_ball_prunes %llu\n",
           static_cast<unsigned long long>(sparse_stats.candidate_ball_prunes));
    printf("Dense BnB config closure %u, conflict %u, branch %s, gap %u, scan_budget %llu, sample %u\n",
           bnb_options.forced_closure ? 1U : 0U,
           bnb_options.conflict_bound ? 1U : 0U, bnb_branch_rule,
           bnb_options.conflict_gap_threshold,
           static_cast<unsigned long long>(bnb_options.conflict_scan_budget),
           bnb_options.branch_sample_size);
    printf("Dense BnB nodes %llu, include %llu, exclude %llu\n",
           static_cast<unsigned long long>(dense_stats.nodes),
           static_cast<unsigned long long>(dense_stats.include_branches),
           static_cast<unsigned long long>(dense_stats.exclude_branches));
    printf("Dense closure calls %llu, rounds %llu, forced_distance_deleted %llu, neighborhood_deleted %llu, forced_incompatibility_prunes %llu, early_bound_prunes %llu, avoided_deletions %llu\n",
           static_cast<unsigned long long>(dense_stats.closure_calls),
           static_cast<unsigned long long>(dense_stats.closure_rounds),
           static_cast<unsigned long long>(dense_stats.forced_distance_deletions),
           static_cast<unsigned long long>(dense_stats.neighborhood_size_deletions),
           static_cast<unsigned long long>(dense_stats.forced_incompatibility_prunes),
           static_cast<unsigned long long>(dense_stats.closure_early_bound_prunes),
           static_cast<unsigned long long>(dense_stats.closure_avoided_deletions));
    printf("Dense matching calls %llu, prunes %llu, edges %llu, max_edges %llu, gap_skips %llu, budget_stops %llu, time %.6f\n",
           static_cast<unsigned long long>(dense_stats.matching_calls),
           static_cast<unsigned long long>(dense_stats.matching_prunes),
           static_cast<unsigned long long>(dense_stats.matching_edges),
           static_cast<unsigned long long>(dense_stats.matching_max_edges),
           static_cast<unsigned long long>(dense_stats.matching_gap_skips),
           static_cast<unsigned long long>(dense_stats.matching_budget_stops),
           dense_stats.matching_time_us / 1000000.0);
    printf("Dense branching calls %llu, evaluated %llu, different %llu, gin_sum %llu, gout_sum %llu, gin_max %u, gout_max %u\n",
           static_cast<unsigned long long>(dense_stats.branch_score_calls),
           static_cast<unsigned long long>(dense_stats.branch_candidates_evaluated),
           static_cast<unsigned long long>(dense_stats.branch_different_from_baseline),
           static_cast<unsigned long long>(dense_stats.branch_gin_sum),
           static_cast<unsigned long long>(dense_stats.branch_gout_sum),
           dense_stats.branch_gin_max, dense_stats.branch_gout_max);
    if(kclub_uses_shrunk_ids){
        for(ui i = 0;i < kclub.size();i++){
            kclub[i] = remain[kclub[i]];
        }
    }
    printf("cost time %.2f\n", timer.elapsed() / 1000000.0);
    fflush(stdout);
    FILE *exact_fp = fopen(output_file.c_str(), "a");
    fprintf(exact_fp, "PP size %lu, search %u subgraph,max_subgraph %u\n", kclub.size(),count,max_subgraph);
    fprintf(exact_fp, "PP scan vertices: %u\n", pp_scan_vertices);
    fprintf(exact_fp, "PP skip degree1: %u\n", pp_skip_degree1);
    fprintf(exact_fp, "PP skip bound: %u\n", pp_skip_bound);
    fprintf(exact_fp, "PP order time: %.2f\n", pp_order_time);
    fprintf(exact_fp, "PP memory limited: %u\n", pp_memory_limited ? 1 : 0);
    fprintf(exact_fp, "kDN matrix budget bytes: %llu\n",
            static_cast<unsigned long long>(kdn_matrix_budget_bytes));
    fprintf(exact_fp, "Direct kDN searches: %u\n", direct_kdn_searches);
    fprintf(exact_fp, "Sparse outer subgraphs: %u\n", sparse_outer_subgraphs);
    fprintf(exact_fp, "Direct kDN bad alloc fallbacks: %u\n",
            direct_kdn_bad_alloc_fallbacks);
    fprintf(exact_fp, "kDN state error: %u\n", kdn_state_error ? 1U : 0U);
    fprintf(exact_fp, "Sparse outer nodes: %llu\n",
            static_cast<unsigned long long>(sparse_stats.nodes));
    fprintf(exact_fp, "Sparse outer include branches: %llu\n",
            static_cast<unsigned long long>(sparse_stats.include_branches));
    fprintf(exact_fp, "Sparse outer exclude branches: %llu\n",
            static_cast<unsigned long long>(sparse_stats.exclude_branches));
    fprintf(exact_fp, "Sparse outer bound prunes: %llu\n",
            static_cast<unsigned long long>(sparse_stats.bound_prunes));
    fprintf(exact_fp, "Sparse outer infeasible prunes: %llu\n",
            static_cast<unsigned long long>(sparse_stats.infeasible_prunes));
    fprintf(exact_fp, "Sparse outer propagated vertices: %llu\n",
            static_cast<unsigned long long>(sparse_stats.propagated_vertices));
    fprintf(exact_fp, "Sparse outer candidate ball prunes: %llu\n",
            static_cast<unsigned long long>(sparse_stats.candidate_ball_prunes));
    fprintf(exact_fp, "Sparse outer BFS calls: %llu\n",
            static_cast<unsigned long long>(sparse_stats.bfs_calls));
    fprintf(exact_fp, "Sparse outer max depth: %u\n", sparse_stats.max_depth);
    fprintf(exact_fp, "Sparse outer kDN handoffs: %llu\n",
            static_cast<unsigned long long>(sparse_stats.kdn_handoffs));
    fprintf(exact_fp, "Sparse outer kDN rejected by estimate: %llu\n",
            static_cast<unsigned long long>(sparse_stats.kdn_rejected_by_estimate));
    fprintf(exact_fp, "Sparse outer kDN bad alloc fallbacks: %llu\n",
            static_cast<unsigned long long>(sparse_stats.kdn_bad_alloc_fallbacks));
    fprintf(exact_fp, "Sparse outer max handoff vertices: %u\n",
            sparse_stats.max_handoff_vertices);
    fprintf(exact_fp, "Dense BnB nodes: %llu\n",
            static_cast<unsigned long long>(dense_stats.nodes));
    fprintf(exact_fp, "Dense BnB include branches: %llu\n",
            static_cast<unsigned long long>(dense_stats.include_branches));
    fprintf(exact_fp, "Dense BnB exclude branches: %llu\n",
            static_cast<unsigned long long>(dense_stats.exclude_branches));
    fprintf(exact_fp, "Dense closure calls: %llu\n",
            static_cast<unsigned long long>(dense_stats.closure_calls));
    fprintf(exact_fp, "Dense closure rounds: %llu\n",
            static_cast<unsigned long long>(dense_stats.closure_rounds));
    fprintf(exact_fp, "Dense closure forced distance deletions: %llu\n",
            static_cast<unsigned long long>(dense_stats.forced_distance_deletions));
    fprintf(exact_fp, "Dense closure neighborhood deletions: %llu\n",
            static_cast<unsigned long long>(dense_stats.neighborhood_size_deletions));
    fprintf(exact_fp, "Dense closure forced incompatibility prunes: %llu\n",
            static_cast<unsigned long long>(dense_stats.forced_incompatibility_prunes));
    fprintf(exact_fp, "Dense closure early bound prunes: %llu\n",
            static_cast<unsigned long long>(dense_stats.closure_early_bound_prunes));
    fprintf(exact_fp, "Dense closure avoided deletions: %llu\n",
            static_cast<unsigned long long>(dense_stats.closure_avoided_deletions));
    fprintf(exact_fp, "Dense matching calls: %llu\n",
            static_cast<unsigned long long>(dense_stats.matching_calls));
    fprintf(exact_fp, "Dense matching prunes: %llu\n",
            static_cast<unsigned long long>(dense_stats.matching_prunes));
    fprintf(exact_fp, "Dense matching edges: %llu\n",
            static_cast<unsigned long long>(dense_stats.matching_edges));
    fprintf(exact_fp, "Dense matching max edges: %llu\n",
            static_cast<unsigned long long>(dense_stats.matching_max_edges));
    fprintf(exact_fp, "Dense matching gap skips: %llu\n",
            static_cast<unsigned long long>(dense_stats.matching_gap_skips));
    fprintf(exact_fp, "Dense matching budget stops: %llu\n",
            static_cast<unsigned long long>(dense_stats.matching_budget_stops));
    fprintf(exact_fp, "Dense matching time: %.6f\n",
            dense_stats.matching_time_us / 1000000.0);
    fprintf(exact_fp, "Dense branching score calls: %llu\n",
            static_cast<unsigned long long>(dense_stats.branch_score_calls));
    fprintf(exact_fp, "Dense branching candidates evaluated: %llu\n",
            static_cast<unsigned long long>(dense_stats.branch_candidates_evaluated));
    fprintf(exact_fp, "Dense branching different from baseline: %llu\n",
            static_cast<unsigned long long>(dense_stats.branch_different_from_baseline));
    fprintf(exact_fp, "Dense branching gin sum: %llu\n",
            static_cast<unsigned long long>(dense_stats.branch_gin_sum));
    fprintf(exact_fp, "Dense branching gout sum: %llu\n",
            static_cast<unsigned long long>(dense_stats.branch_gout_sum));
    fprintf(exact_fp, "Dense branching gin max: %u\n", dense_stats.branch_gin_max);
    fprintf(exact_fp, "Dense branching gout max: %u\n", dense_stats.branch_gout_max);
    fprintf(exact_fp, "PP cost time %.2f\n", timer.elapsed() / 1000000.0);
    bool exact = !time_out && !pp_memory_limited && !kdn_state_error
            && timer.elapsed() / 1000000.0 < time_limit_seconds;
    if(!exact){
        fprintf(exact_fp, "Exact: 0\n");
    }else{
        fprintf(exact_fp, "Exact: 1\n");
    }
    fprintf(exact_fp, "preprocess stage: exact end\n");
    fflush(exact_fp);
    fclose(exact_fp);
    interrupt(exact, output_solution, kclub);
}

void Graph::remove_vertex(ui u){
    deleted[u] = 1;
    // for(ept i = pstart[u];i < pend[u];i++){
    //     ui v = edges[i];
    //     if(deleted[v])continue;
    //     for(ept j = pstart[v];j < pend[v];j++){
    //         if(edges[j] == u){
    //             edges[j] = edges[pend[v] - 1];
    //             pend[v]--;
    //             break;
    //         }
    //     }
    // }
}

void Graph::shrink_graph(){
    remain_num = 0;
    for(ui i = 0;i < n;i++){
        if(deleted[i] == 0){
            remain[remain_num++] = i;
            remain_rid[i] = remain_num - 1;
        }
    }
    ept edge_pt = 0;
    for(ui i = 0;i < remain_num;i++){
        ui u = remain[i];
        ept tmp = pstart[u];
        pstart[i] = edge_pt;
        for(ept j = tmp;j < pend[u];j++){
            ui v = edges[j];
            if(deleted[v] == 0){
                edges[edge_pt++] = remain_rid[v];
            }
        }
        pend[i] = edge_pt;
    }
    for(ui i = 0;i < remain_num;i++){
        deleted[i] = 0;
    }
    
}

void Graph::test_shrink_graph(){
    // 随机删除一半顶点
    for(ui i = 0; i < n; i++){
        deleted[i] = 0;
    }
    for(ui i = 0; i < n/2; i++){
        ui u = rand() % n;
        deleted[u] = 1;
    }
    
    // 保存原图信息
    ept *t_pstart = new ept[n];
    ept *t_pend = new ept[n];
    ui *t_edges = new ui[2*m];
    ui *t_deleted = new ui[n];
    for(ui i = 0; i < n; i++){
        t_pstart[i] = pstart[i];
        t_pend[i] = pend[i];
        t_deleted[i] = deleted[i];
    }
    for(ept i = 0; i < 2*m; i++){
        t_edges[i] = edges[i];
    }
    
    // 收缩图
    shrink_graph();
    
    // 验证每条边
    for(ui i = 0; i < remain_num; i++){
        ui orig_u = remain[i]; // 收缩图中顶点i对应原图中的顶点
        
        for(ept j = pstart[i]; j < pend[i]; j++){
            ui v = edges[j]; // 收缩图中的邻居
            ui orig_v = remain[v]; // 对应原图中的顶点
            
            // 检查在原图中是否存在从orig_u到orig_v的边
            bool edge_found = false;
            for(ept k = t_pstart[orig_u]; k < t_pend[orig_u]; k++){
                if(t_edges[k] == orig_v){
                    edge_found = true;
                    break;
                }
            }
            
            if(!edge_found){
                printf("错误：收缩图中边(%u,%u)在原图中对应的边(%u,%u)不存在\n", 
                       i, v, orig_u, orig_v);
            }
        }
    }
    
    // 验证原图中未删除顶点间的所有边是否都在收缩图中
    for(ui i = 0; i < n; i++){
        if(t_deleted[i]) continue; // 跳过已删除顶点
        
        ui new_i = remain_rid[i]; // 原图顶点i在收缩图中的编号
        
        for(ept j = t_pstart[i]; j < t_pend[i]; j++){
            ui orig_v = t_edges[j];
            if(t_deleted[orig_v]) continue; // 跳过已删除邻居
            
            ui new_v = remain_rid[orig_v]; // 邻居在收缩图中的编号
            
            // 检查在收缩图中是否存在从new_i到new_v的边
            bool edge_found = false;
            for(ept k = pstart[new_i]; k < pend[new_i]; k++){
                if(edges[k] == new_v){
                    edge_found = true;
                    break;
                }
            }
            
            if(!edge_found){
                printf("错误：原图中边(%u,%u)在收缩图中对应的边(%u,%u)不存在\n", 
                       i, orig_v, new_i, new_v);
            }
        }
    }
    
    delete[] t_pstart;
    delete[] t_pend;
    delete[] t_edges;
    delete[] t_deleted;
    
    printf("图收缩验证完成\n");
}

void Graph::debug(){
    ui vertex[] = {
        557779, 557781 ,557786 ,557859 ,557810 ,557811, 557812,557851, 557858 ,557862, 557864, 557865, 557866 ,557867 ,557868 ,557874 ,557785 ,557860
    };
    ui vn = 18;
    for(ui i = 0;i < n;i++){
        deleted[i] = 1;
    }
    for(ui i = 0;i < vn;i++){
        deleted[vertex[i]] = 0;
    }
    for(ui i = 0;i < vn;i++){
        ui u = vertex[i];
        ui cnt = extract_k_neighbor_and_store(u,K,ids,rid);
        printf("vertex %u size %u\n", u, cnt);

    }
}
