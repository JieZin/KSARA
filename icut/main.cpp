#include "GRBInterface.h"
#include "KGraph.h"
#include "ConnectorEnumeration.h"
#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

namespace {

struct CommandLine {
	vector<string> pos;
	double time_limit = 3600.0;
	int threads = 1;
	bool help = false;
};

void PrintUsage(const char *program)
{
	cerr << "Usage:\n"
	     << "  " << program << " [--time-limit SEC] [--threads N] Preprocess TYPE FILE K\n"
	     << "  " << program << " [--time-limit SEC] [--threads N] S2 TYPE FILE\n"
	     << "  " << program << " [--time-limit SEC] [--threads N] CutLike TYPE FILE K\n"
	     << "  " << program << " [--time-limit SEC] [--threads N] ICUT TYPE FILE K\n"
	     << "  " << program << " [--time-limit SEC] [--threads N] 3ClubPathLike TYPE FILE\n"
	     << "  " << program << " [--time-limit SEC] [--threads N] 4ClubPathLike TYPE FILE\n"
	     << "  " << program << " [--time-limit SEC] [--threads N] Veremyev TYPE FILE K\n"
	     << "  " << program << " [--time-limit SEC] [--threads N] CHC TYPE FILE K\n"
	     << "\nDefaults: --time-limit 3600 --threads 1\n";
}

bool ParseDouble(const char *s, double &value)
{
	char *end = NULL;
	errno = 0;
	value = strtod(s, &end);
	return errno == 0 && end != s && *end == '\0';
}

bool ParseInt(const char *s, int &value)
{
	char *end = NULL;
	errno = 0;
	long parsed = strtol(s, &end, 10);
	if (errno != 0 || end == s || *end != '\0' ||
		parsed < numeric_limits<int>::min() || parsed > numeric_limits<int>::max()) return false;
	value = static_cast<int>(parsed);
	return true;
}

bool ParseCommandLine(int argc, char *argv[], CommandLine &cmd)
{
	for (int i = 1; i < argc; ++i)
	{
		string arg = argv[i];
		if (arg == "--help" || arg == "-h")
		{
			cmd.help = true;
			return true;
		}
		else if (arg == "--time-limit" || arg == "-t")
		{
			if (++i >= argc || !ParseDouble(argv[i], cmd.time_limit) || cmd.time_limit <= 0.0)
			{
				cerr << "ERROR: --time-limit expects a positive number of seconds.\n";
				return false;
			}
		}
		else if (arg == "--threads")
		{
			if (++i >= argc || !ParseInt(argv[i], cmd.threads) || cmd.threads <= 0)
			{
				cerr << "ERROR: --threads expects a positive integer.\n";
				return false;
			}
		}
		else
		{
			cmd.pos.push_back(arg);
		}
	}
	return true;
}

bool RequireArgs(const CommandLine &cmd, size_t count)
{
	if (cmd.pos.size() >= count) return true;
	cerr << "ERROR: Not enough arguments for command";
	if (!cmd.pos.empty()) cerr << " '" << cmd.pos[0] << "'";
	cerr << ".\n";
	return false;
}

long ParseK(const string &s)
{
	return atol(s.c_str());
}

string TimeLimitLabel()
{
	double limit = TimeLimitSeconds();
	double rounded = floor(limit + 0.5);
	ostringstream out;
	if (fabs(limit - rounded) < 1e-9)
		out << static_cast<long long>(rounded);
	else if (limit >= 0.01)
	{
		out.setf(ios::fixed);
		out.precision(2);
		out << limit;
	}
	else
		out << limit;
	return out.str();
}

void PrintUnknownDueToTimeout()
{
	cout << "? >" << TimeLimitLabel() << endl;
}

void PrintSolutionToStderr(KGraph &g, long k, const vector<long> &solution, bool include_count)
{
	if (include_count) cerr << "# nodes in " << k << "club = " << solution.size() << endl;
	cerr << "Maximum " << k << "club nodes are: ";
	for (long i = 0; i < solution.size(); i++)
		cerr << solution[i] << " ";
	cerr << endl;
	vector<long> mutable_solution = solution;
	cerr << "Is it actually a k-club? " << g.IsKClub(mutable_solution, k);
}

vector<long> RunHeuristicAndPreprocess(KGraph &g, long k)
{
	cerr << "# phase=preprocess status=start elapsed=" << ElapsedSeconds() << endl;
	vector<long> solution = HeuristicAndPreprocess(g, k);
	cerr << "# phase=preprocess status=done incumbent=" << solution.size()
	     << " elapsed=" << ElapsedSeconds() << endl;
	return solution;
}

void LogSolveStart(const string &method)
{
	cerr << "# phase=solve status=start method=" << method
	     << " remaining=" << max(0.0, RemainingTimeSeconds()) << endl;
}

} // namespace

int main(int argc, char *argv[])
{
	cout.setf(ios::fixed);
	cout.precision(2);
	cerr.setf(ios::unitbuf);

	CommandLine cmd;
	if (!ParseCommandLine(argc, argv, cmd))
	{
		PrintUsage(argv[0]);
		return EXIT_FAILURE;
	}
	if (cmd.help)
	{
		PrintUsage(argv[0]);
		return EXIT_SUCCESS;
	}
	if (cmd.pos.empty())
	{
		cerr << "ERROR: Not enough arguments.\n";
		PrintUsage(argv[0]);
		return EXIT_FAILURE;
	}

	ConfigureRun(cmd.time_limit, cmd.threads);
	const string command = cmd.pos[0];

	if (command == "Preprocess")
	{
		if (!RequireArgs(cmd, 4)) return EXIT_FAILURE;
		KGraph g(cmd.pos[2], cmd.pos[2], cmd.pos[1]);
		long k = ParseK(cmd.pos[3]);
		cout << g.name << " " << g.n << " " << g.m << " ";
		cout.flush();

		vector<long> DROP_Solution = RunHeuristicAndPreprocess(g, k);

		cout << DROP_Solution.size() << " " << g.ConnectedVertices() << " " << g.m << " " << ElapsedSeconds();
		cout << "\n";
	}
	else if (command == "S2")
	{
		if (!RequireArgs(cmd, 3)) return EXIT_FAILURE;
		KGraph g(cmd.pos[2], cmd.pos[2], cmd.pos[1]);
		long k = 2;
		cout << g.name << " " << k << " " << g.n << " ";
		cout.flush();

		vector<long> DROP_Solution = RunHeuristicAndPreprocess(g, k);

		bool subOpt;
		vector<long> Optimal_Solution;
		if (RemainingTimeSeconds() > 0.0)
		{
			LogSolveStart(command);
			Optimal_Solution = solve2Club(g, k, DROP_Solution, subOpt);
		}
		else
			subOpt = true;

		if (!subOpt) cout << Optimal_Solution.size() << " " << ElapsedSeconds() << endl;
		else PrintUnknownDueToTimeout();
		cout << "\n";
		if (subOpt) cerr << "Model is infeasible, timed out, or hit another problem." << endl;
		else PrintSolutionToStderr(g, k, Optimal_Solution, false);
	}
	else if (command == "CutLike")
	{
		if (!RequireArgs(cmd, 4)) return EXIT_FAILURE;
		KGraph g(cmd.pos[2], cmd.pos[2], cmd.pos[1]);
		long k = ParseK(cmd.pos[3]);
		cout << g.name << " " << k << " " << g.n << " ";
		cout.flush();

		vector<long> DROP_Solution = RunHeuristicAndPreprocess(g, k);

		bool subOpt;
		vector<long> Optimal_Solution;
		if (RemainingTimeSeconds() > 0.0)
		{
			LogSolveStart(command);
			Optimal_Solution = solveMaxKClub_CutLike(g, k, DROP_Solution, subOpt);
		}
		else
			subOpt = true;

		if (!subOpt) cout << Optimal_Solution.size() << " " << ElapsedSeconds() << endl;
		else PrintUnknownDueToTimeout();
		cout << "\n";
		if (subOpt) cerr << "Model is infeasible, timed out, or hit another problem." << endl;
		else PrintSolutionToStderr(g, k, Optimal_Solution, true);
	}
	else if (command == "ICUT")
	{
		if (!RequireArgs(cmd, 4)) return EXIT_FAILURE;
		KGraph g(cmd.pos[2], cmd.pos[2], cmd.pos[1]);
		long k = ParseK(cmd.pos[3]);
		cout << g.name << " " << k << " " << g.n << " ";
		cout.flush();

		vector<long> BestKClub = RunHeuristicAndPreprocess(g, k);
		if (RemainingTimeSeconds() > 0.0)
		{
			LogSolveStart(command);
			ICUT(g, k, BestKClub);
		}
		else
			cout << "bestLB = " << BestKClub.size() << ", bestUB = " << g.n << " ";

		cout << g.name << " " << k << " " << BestKClub.size() << " " << ElapsedSeconds() << endl;
		cout << "Total time = " << ElapsedSeconds() << endl;
		PrintSolutionToStderr(g, k, BestKClub, true);
	}
	else if (command == "3ClubPathLike")
	{
		if (!RequireArgs(cmd, 3)) return EXIT_FAILURE;
		KGraph g(cmd.pos[2], cmd.pos[2], cmd.pos[1]);
		long k = 3;
		cout << g.name << " " << g.n << " ";
		cout.flush();

		vector<long> DROP_Solution = RunHeuristicAndPreprocess(g, k);

		bool subOpt;
		vector<long> Optimal_Solution;
		if (RemainingTimeSeconds() > 0.0)
		{
			LogSolveStart(command);
			Optimal_Solution = Pathlike_3Club(g, DROP_Solution, subOpt);
		}
		else
			subOpt = true;

		if (!subOpt) cout << Optimal_Solution.size() << " " << ElapsedSeconds() << endl;
		else PrintUnknownDueToTimeout();
		cout << "\n";
		if (subOpt) cerr << "Model is infeasible, timed out, or hit another problem." << endl;
		else PrintSolutionToStderr(g, k, Optimal_Solution, false);
	}
	else if (command == "4ClubPathLike")
	{
		if (!RequireArgs(cmd, 3)) return EXIT_FAILURE;
		KGraph g(cmd.pos[2], cmd.pos[2], cmd.pos[1]);
		long k = 4;
		cout << g.name << " " << g.n << " ";
		cout.flush();

		vector<long> DROP_Solution = RunHeuristicAndPreprocess(g, k);

		bool subOpt;
		vector<long> Optimal_Solution;
		if (RemainingTimeSeconds() > 0.0)
		{
			LogSolveStart(command);
			Optimal_Solution = Pathlike_4Club(g, DROP_Solution, subOpt);
		}
		else
			subOpt = true;

		if (!subOpt) cout << Optimal_Solution.size() << " " << ElapsedSeconds() << endl;
		else PrintUnknownDueToTimeout();
		cout << "\n";
		if (subOpt) cerr << "Model is infeasible, timed out, or hit another problem." << endl;
		else PrintSolutionToStderr(g, k, Optimal_Solution, false);
	}
	else if (command == "Veremyev")
	{
		if (!RequireArgs(cmd, 4)) return EXIT_FAILURE;
		KGraph g(cmd.pos[2], cmd.pos[2], cmd.pos[1]);
		long k = ParseK(cmd.pos[3]);
		cout << g.name << " " << k << " " << g.n << " ";
		cout.flush();

		vector<long> DROP_Solution = RunHeuristicAndPreprocess(g, k);

		bool subOpt;
		vector<long> Optimal_Solution;
		if (RemainingTimeSeconds() > 0.0)
		{
			LogSolveStart(command);
			Optimal_Solution = MaxKclubRevisedVeremyevFormulation(g, k, DROP_Solution, subOpt);
		}
		else
			subOpt = true;

		if (!subOpt) cout << Optimal_Solution.size() << " " << ElapsedSeconds() << endl;
		else PrintUnknownDueToTimeout();
		cout << "\n";
		if (subOpt) cerr << "Model is infeasible, timed out, or hit another problem." << endl;
		else PrintSolutionToStderr(g, k, Optimal_Solution, false);
	}
	else if (command == "CHC")
	{
		if (!RequireArgs(cmd, 4)) return EXIT_FAILURE;
		KGraph g(cmd.pos[2], cmd.pos[2], cmd.pos[1]);
		long k = ParseK(cmd.pos[3]);
		cout << g.name << " " << k << " " << g.n << " ";
		cout.flush();

		vector<long> DROP_Solution = RunHeuristicAndPreprocess(g, k);

		bool subOpt;
		vector<long> Optimal_Solution;
		if (RemainingTimeSeconds() > 0.0)
		{
			LogSolveStart(command);
			Optimal_Solution = solveMaxClubCHC(g, k, DROP_Solution, subOpt);
		}
		else
			subOpt = true;

		if (!subOpt) cout << Optimal_Solution.size() << " " << ElapsedSeconds() << endl;
		else PrintUnknownDueToTimeout();
		cout << "\n";
		if (subOpt) cerr << "Model is infeasible, timed out, or hit another problem." << endl;
		else PrintSolutionToStderr(g, k, Optimal_Solution, false);
	}
	else
	{
		cerr << "ERROR: Your command is not valid: " << command << "\n";
		PrintUsage(argv[0]);
		return EXIT_FAILURE;
	}
	return EXIT_SUCCESS;
}
