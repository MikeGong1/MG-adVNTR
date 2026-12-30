#include <cstdio>
#include <iostream>
#include <string>
#ifdef ADVNTR_STREAM
#include <functional>
void scan_unmapped(const char*, const char*,
                   const std::function<void(const std::string&, int, const std::string&)>&);
#endif
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <cstring>
#include <map>
#include <algorithm>
#include <iterator>
#include <vector>
#include <queue>
#include <set>


using namespace std;

int min_number_of_keyword_matches = 5;
int max_reads_to_report_for_vntr = 2000;

vector<int> vntr_ids;

struct count_t
{
    int value = 0;
};

// Complete the five transitions per reachable trie node in breadth-first
// order. A terminal links to its suffix matches without copying their sets.
struct Node {
    int go[5] = {};
    int first = -1;
};
struct Match {
    int locus, next;
};

static inline int char_to_num(char ch) {
    switch (ch) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default: return 4;
    }
}

class Matcher {
    vector<Node> nodes{1};
    vector<Match> matches;
    vector<int> ids;
    vector<int> counts;
    vector<int> touched;

    void add(const string& word, int locus) {
        int state = 0;
        for (char ch : word) {
            int symbol = char_to_num(ch);
            if (nodes[state].go[symbol] == 0) {
                nodes[state].go[symbol] = nodes.size();
                nodes.emplace_back();
            }
            state = nodes[state].go[symbol];
        }
        matches.push_back({locus, nodes[state].first});
        nodes[state].first = matches.size() - 1;
    }

    void complete() {
        vector<int> fail(nodes.size());
        queue<int> q;
        for (int next : nodes[0].go)
            if (next) q.push(next);
        while (!q.empty()) {
            int state = q.front();
            q.pop();
            const Node& suffix = nodes[fail[state]];
            if (suffix.first != -1) {
                int *tail = &nodes[state].first;
                while (*tail != -1) tail = &matches[*tail].next;
                *tail = suffix.first;
            }
            for (int ch = 0; ch < 5; ++ch) {
                int& next = nodes[state].go[ch];
                if (next) {
                    fail[next] = suffix.go[ch];
                    q.push(next);
                } else {
                    next = suffix.go[ch];
                }
            }
        }
    }

 public:
    Matcher() {
        map<int, int> slots;
        string line, token;
        while (getline(cin, line)) {
            istringstream iss(line);
            if (!(iss >> token)) break;
            int id = atoi(token.c_str());
            vntr_ids.push_back(id);
            auto slot = slots.emplace(id, ids.size());
            if (slot.second) ids.push_back(id);
            // Deduplication is per input line, before non-ACGT symbols
            // collapse into the fifth class. Distinct words can share a node.
            set<string> words;
            while (iss >> token) words.insert(token);
            for (const string& word : words) add(word, slot.first->second);
        }
        counts.resize(ids.size());
        complete();
    }

    template<class Report>
    void scan(const string& sequence, Report report) {
        int state = 0;
        for (char ch : sequence) {
            state = nodes[state].go[char_to_num(ch)];
            for (int i = nodes[state].first; i != -1; i = matches[i].next) {
                int slot = matches[i].locus;
                if (!counts[slot]++) touched.push_back(slot);
            }
        }
        // Only loci with at least one match occurred in the original map,
        // even for a non-positive --min_matches.
        for (int slot : touched) {
            if (counts[slot] >= min_number_of_keyword_matches)
                report(ids[slot], counts[slot]);
            counts[slot] = 0;
        }
        touched.clear();
    }
};

int usage(int status=0)
{
	cerr << "Program: adVNTR-Filtering" << endl;
	cerr << "usage: adVNTR-Filtering sequences.fa [options] < keywords.txt > output.txt" << endl;
	cerr << "\n" << "Options:" << endl;
	cerr << "--min_matches INT" << "\t" << "Minimum number of matches to accept a read" << endl;
	return status;
}

int main(int argc,char **argv)
{
#ifdef ADVNTR_STREAM
    if (argc != 3) return 2;
#else
    if (argc < 2)
        return usage(1);
    if (strcmp(argv[1], "--help") == 0)
        return usage(0);
    if (argc >= 3 and strcmp(argv[2], "--min_matches") == 0)
        min_number_of_keyword_matches = atoi(argv[3]);

#endif
    Matcher matcher;
    if (cin.bad() || std::ferror(stdin)) {
        cerr << "Cannot read keyword input" << endl;
        return 1;
    }

    map<int, map<string, count_t> > vntr_read_list;
    map<string, string> read_sequences;
    auto accept = [&](const string& original, int part, const string& seq) {
        // Defer FASTA suffix formatting until the first match for this read.
        string suffixed;
        matcher.scan(seq, [&](int vntr_id, int occurrence) {
            auto& reads = vntr_read_list[vntr_id];
            // Keep the historical strict comparison and last accepted
            // sequence for a repeated name. Output ranking is unchanged.
            if (reads.size() > size_t(max_reads_to_report_for_vntr) * 3) return;
            if (part && suffixed.empty())
                suffixed = original + (part == 1 ? "/1" : "/2");
            const string& name = part ? suffixed : original;
            reads[name].value = occurrence;
            read_sequences[name] = seq;
        });
    };
#ifdef ADVNTR_STREAM
    try {
        scan_unmapped(argv[1], argv[2], accept);
    } catch (const std::exception& e) {
        cerr << e.what() << endl;
        return 1;
    }
#else
    string name, seq;
    ifstream in2(argv[1], ios::in);
    if (!in2) {
        cerr << "Cannot open FASTA input" << endl;
        return 1;
    }
    while (getline(in2, name)) {
        // The extractor supplies one header and one sequence per read.
        if (!getline(in2, seq)) {
            cerr << "Cannot read complete FASTA pair" << endl;
            return 1;
        }
        name = name.substr(1);
        accept(name, 0, seq);
    }
    if (in2.bad() || !in2.eof()) {
        cerr << "Cannot read FASTA input" << endl;
        return 1;
    }
    in2.clear();  // The final getline sets failbit on normal EOF.
    in2.close();
    if (in2.fail()) {
        cerr << "Cannot close FASTA input" << endl;
        return 1;
    }

#endif

    set<string> filtered_reads;
    map<int, vector<pair<int, string> > > vntr_filtered_reads;
    for (int i = 0; i < vntr_ids.size(); i++)
    {
    	int vntr_id = vntr_ids[i];
        for (map<string, count_t>::iterator it = vntr_read_list[vntr_id].begin(); it != vntr_read_list[vntr_id].end(); it++)
        {
            string read_name = it->first;
            int occurrence = it->second.value;
            vntr_filtered_reads[vntr_id].push_back(make_pair(occurrence, read_name));
    	}

        int result_size = vntr_filtered_reads[vntr_id].size();
        if (result_size > max_reads_to_report_for_vntr)
            result_size = max_reads_to_report_for_vntr;
		cout << vntr_id << " " << result_size;
    	if (vntr_filtered_reads[vntr_id].size() > 0)
    	{
			std::sort(vntr_filtered_reads[vntr_id].rbegin(), vntr_filtered_reads[vntr_id].rend());
			for (int j = 0; j < vntr_filtered_reads[vntr_id].size(); j++)
			{
				filtered_reads.insert(vntr_filtered_reads[vntr_id][j].second);
				cout << " " << vntr_filtered_reads[vntr_id][j].second;
				if (j >= max_reads_to_report_for_vntr)
					break;
			}
    	}
		cout << endl;
    }

//    cerr << "Printing read sequences" << endl;
    for (std::set<string>::iterator it = filtered_reads.begin(); it != filtered_reads.end(); it++)
    {
    	string name = *it;
    	cout << name << " " << read_sequences[name] << endl;
    }
    // A partial selector file can otherwise look like zero unmapped support.
    cout.flush();
    const bool write_failed = !cout || std::ferror(stdout);
    if (std::fclose(stdout) != 0 || write_failed) {
        std::fputs("Cannot write or close filtering output\n", stderr);
        return 1;
    }
    return 0;

}
