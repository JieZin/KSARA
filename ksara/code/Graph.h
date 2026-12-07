#ifndef GRAPH_H
#define GRAPH_H

#include "Utility.h"
#include "Timer.h"
#include "LinearHeap.h"
#include <string>
#include <vector>
#include "Bnb_Solver.h"
#include "Commondefine.h"
#include <cstdint>

class Graph {
private:
    bool time_out;
    double time_limit_seconds;
    Timer global_timer;
    std::string dir; //input graph directory
    std::string output_dir;//output directory
    std::string output_file;//output filename
    long long n; //number of nodes of the graph
    long long m; //number of edges of the graph
    long long km;
    ui K; //the value of k in k-club

    ept *pstart; //offset of neighbors of nodes
    ept *pend; //used in search

    ui *edges; //adjacent ids of edges

    ui *degree;
    ui *kdegree; //num of vertices in distance k

    ui *visit_stamp; // visited iff visit_stamp[v] equals the current epoch
    ui visit_epoch;
    ui *que;

    //used to store and deliver extracted k-neighbor to bnb solver
    ui *ids;
    ui ids_n;
    ui *rid;

    std::vector<std::pair<ui, ui> > edge_list; //deliver edge list to bnb solver
    
    ui *deleted;


    ui *remain;
    ui *remain_rid;
    ui remain_num;

    ui best_solution_size;
    ui *best_solution;

    ui *degree_order;
    ui *degree_rid;


    ListLinearHeap *s_heap;
    ui *degeneracy;
    ui *degeneracy_order;
    ui *degeneracy_order_pos;

    std::vector<ui> *k_nb; 
    std::uint64_t mrm_cache_budget_bytes;
    std::uint64_t kdn_matrix_budget_bytes;
    std::uint64_t lb_cache_budget_bytes;
    std::uint64_t lb_cache_peak_capacity_bytes;
    ui lb_cache_cached_vertices;
    bool lb_cache_budget_reached;
    bool lb_cache_allocation_failed;
    ui salb_seed_limit;
    ui salb_seeds_retained;
    ui salb_seeds_started;
    BnbOptions bnb_options;
    double lb_budget_override_seconds;
    double lb_budget_seconds;
    double lb_budget_deadline_seconds;
    double lb_budget_stage_start_seconds;
    bool lb_budget_reached;
    std::string lb_budget_stop_reason;
    double lb_budget_predicted_remaining_seconds;
    std::uint64_t lb_budget_work_done;
    std::uint64_t lb_budget_work_total;
    ui lb_base_size;

    std::vector<ui> kclub;

    bool time_limit_reached(const char *phase);
    bool lb_budget_should_stop(const char *predicted_reason = "predicted-overrun",
            std::uint64_t work_done = 0, std::uint64_t work_total = 0,
            double prediction_margin = 0.0);
    void interrupt(bool exact, bool output_solution, const std::vector<ui> &solution);
    ui next_visit_epoch();
    bool cache_lb_neighborhood(ui vertex, ui first, ui count);

public:
    Timer timer;

    Graph(const char *_dir, const int _K, const double _time_limit_seconds, const std::string &_output_dir = "result");
    
    ~Graph() ;

    void allocateMemory(ui n, ui m) ;

    void read_graph() ;

    void load_graph(ui _n,const std::vector<std::pair<ui, ui> > &vp) ;

    void initialization() ;

    ui extract_k_neighbor(ui u,ui k);

    ui extract_k_neighbor_and_store(ui u,ui k,ui *ids,ui *rid);

    void explore_k_neighbor();

    void vertex_to_edge(ui num,ui *list,ui *rid,std::vector<std::pair<ui, ui> > &vp);

    void kclub_exact();

    ui k2_base_LB(bool report = true);

    ui odd_k_LB(bool report = true);

    ui clique_base_LB();

    ui new_odd_k_LB(bool report = true);

    ui new_odd_k3_LB(bool report = true);

    ui DROP_base_LB();

    ui DROP_array(ui _idn,ui *_id,ui *_rid ,double time_limit);

    ui IDROP_base_LB();

    ui kclique_DROP();

    void DRM(ui _LB, bool report = true, bool reset_deleted = true);

    void new_DRM(ui _LB, bool report = true);

    void hybrid_MRM(ui _LB, bool report = true);

    void set_mrm_cache_budget_gb(double budget_gb);

    void set_kdn_matrix_budget_gb(double budget_gb);

    void set_lb_budget_seconds(double budget_seconds);
    void set_lb_cache_budget_gb(double budget_gb);
    void set_salb_seed_limit(ui limit);

    void set_bnb_options(const BnbOptions &options);

    std::string initResultfile(const std::string &result_dir);

    void LB_cmp();

    void preprocess();

    void init_solution();

    void print_solution();

    void init_kedge();

    void degen();

    void pp(const std::string &lb_method = "new",
            const std::string &reduction_method = "mrm",
            const std::string &mode = "preprocess",
            bool output_solution = false);

    void remove_vertex(ui u);
    
    void shrink_graph();

    void test_shrink_graph();

    void debug();
};



#endif
