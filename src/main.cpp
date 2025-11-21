#include "SLAB.h"
#include <iostream>
#include <string>
#include <vector>
#include <stdexcept>

using namespace std;

int main(int argc, char* argv[]) {
    if (argc < 2) {
        print_usage();
        return 1;
    }

    string mode = argv[1];
    vector<string> args;
    for (int i = 2; i < argc; i++) {
        args.push_back(argv[i]);
    }

    try {
        if (mode == "mc") {
            run_mc_mode(args);
        } else if (mode == "lc") {
            run_lc_mode(args);
        } else {
            cerr << "Error: Unknown mode '" << mode << "'\n";
            print_usage();
            return 1;
        }
    } catch (const exception& e) {
        cerr << "Error: " << e.what() << endl;
        return 1;
    }

    return 0;
}