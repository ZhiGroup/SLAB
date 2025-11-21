#include <iostream>
#include <sstream>
#include <string>
#include <cstdlib>
#include <vector>
#include <istream>
#include <cassert>
#include <fstream>

using namespace std;

int M, W;
long double L;

string skipMeta(ifstream& in) {
  string s;
  while (getline(in, s)) {
    if ((int)s.size() < 2 || s[0] != '#' || s[1] != '#') break;
  }
  return s;
}

int getMAndSiteCount(string input_filepath, vector<int>& finalOrder) {
  ifstream in(input_filepath);
  skipMeta(in);
  
  M = 0;
  int startPos = in.tellg();
  string s; getline(in, s);
  int tabs = 0;
  for (int i = 0; i < (int)s.size(); ++i) {
    if (s[i] == '\t') ++tabs;
    if (tabs >= 9 && s[i] == '|') ++M;
  }
  in.seekg(startPos);
  M *= 2;
  
  vector<int> pre(M), a(M), b(M);
  for (int i = 0; i < M; ++i) pre[i] = i;
  
  vector<int> div(M, 0), d(M), e(M);
  
  int site = 0;
  vector<int> positions;
  // Replace VLA with vector
  vector<char> line(2 * M + 5000);
  
  in.seekg(0, ios::end);
  if (in.peek() == '\n') in.seekg(-1, ios::cur);
  in.seekg(-2 * M, ios::cur);
  
  while (in.tellg() >= 0) {
    while (in.peek() != '\n') in.seekg(-1, ios::cur);
    streampos pos = in.tellg();
    in.seekg(1, ios::cur);
    in.getline(line.data(), line.size());
    in.seekg(pos - (streampos)1);
    in.seekg(-2 * M, ios::cur);
    if (line[0] == '#' && line[1] == 'C') break;
    
    int offset = 0, tabs = 0;
    string position;
    while (tabs < 9) {
      if (tabs == 1 && line[offset] != '\t') position += line[offset];
      if (line[offset] == '\t') ++tabs;
      ++offset;
    }
    positions.push_back(stoi(position));
    
    int u = 0, v = 0, p = site + 1, q = site + 1;
    for (int i = 0; i < M; ++i) {
      int id = pre[i];
      if (div[i] > p) p = div[i];
      if (div[i] > q) q = div[i];
      assert(line[offset + (id / 2) * 4 + 1] == '|');
      if (line[offset + (id / 2) * 4 + (id % 2) * 2] == '0') {
        a[u] = id;
        d[u] = p;
        ++u; p = 0;
      } else {
        b[v] = id;
        e[v] = q;
        ++v; q = 0;
      }
    }
    for (int i = 0; i < u; ++i) { pre[i] = a[i]; div[i] = d[i]; }
    for (int i = 0; i < v; ++i) { pre[u + i] = b[i]; div[u + i] = e[i]; }
    
    ++site;
  }
  
  finalOrder = pre;
  in.close();
  return site;
}

void printUsage(const char* programName) {
  cerr << "Program: cPBWT (Positional Burrows-Wheeler Transform)" << endl;
  cerr << endl;
  cerr << "Usage: " << programName << " [options] parameters" << endl;
  cerr << endl;
  cerr << "Required Parameters:" << endl;
  cerr << "  --readVcf <file>      VCF file" << endl;
  cerr << "  --map <file>          Genetic Mapping file" << endl;
  cerr << endl;
  cerr << "Optional Parameters:" << endl;
  cerr << "  --writeTo <filename>  Output filename and location [Default = VCF filename]" << endl;
  cerr << "  --length <float>      Block length (in cM) [Default = 1.0]" << endl;
  cerr << "  --width <integer>     Number of haplotypes in block [Default = 100]" << endl;
  cerr << endl;
  cerr << "Alternative Usage:" << endl;
  cerr << "  " << programName << " <vcf_file> <output_prefix> <length> <width> <map_file>" << endl;
}

int main(int argc, char* argv[]) {
  ios_base::sync_with_stdio(0); cin.tie(0);
  
  string vcfFile, mapFile, outputPrefix;
  L = 1.0;
  W = 100;
  
  if (argc == 1) {
    printUsage(argv[0]);
    return 1;
  }
  
  bool useTags = false;
  for (int i = 1; i < argc; i++) {
    string arg = argv[i];
    if (arg.substr(0, 2) == "--") {
      useTags = true;
      break;
    }
  }
  
  if (useTags) {
    for (int i = 1; i < argc; i++) {
      string arg = argv[i];
      
      if (arg == "--readVcf" && i + 1 < argc) {
        vcfFile = argv[++i];
      }
      else if (arg == "--map" && i + 1 < argc) {
        mapFile = argv[++i];
      }
      else if (arg == "--writeTo" && i + 1 < argc) {
        outputPrefix = argv[++i];
      }
      else if (arg == "--length" && i + 1 < argc) {
        L = atof(argv[++i]);
      }
      else if (arg == "--width" && i + 1 < argc) {
        W = atoi(argv[++i]);
      }
      else if (arg == "--help") {
        printUsage(argv[0]);
        return 0;
      }
      else {
        cerr << "Unknown option or missing argument: " << arg << endl;
        printUsage(argv[0]);
        return 1;
      }
    }
    
    if (vcfFile.empty()) {
      cerr << "Error: --readVcf argument is required" << endl;
      printUsage(argv[0]);
      return 1;
    }
    if (mapFile.empty()) {
      cerr << "Error: --map argument is required" << endl;
      printUsage(argv[0]);
      return 1;
    }
    
    if (outputPrefix.empty()) {
      size_t lastDot = vcfFile.find_last_of(".");
      if (lastDot != string::npos) {
        outputPrefix = vcfFile.substr(0, lastDot);
      } else {
        outputPrefix = vcfFile;
      }
    }
  } else {
    if (argc != 6) {
      cerr << "Usage with positional arguments: " << argv[0] << " <vcf_file> <output_prefix> <length> <width> <map_file>" << endl;
      cerr << "Or use tagged arguments: " << argv[0] << " --readVcf <file> --map <file> [options]" << endl;
      return 1;
    }
    vcfFile = argv[1];
    outputPrefix = argv[2];
    L = atof(argv[3]);
    W = atoi(argv[4]);
    mapFile = argv[5];
  }
  
  cout << "Running cPBWT with parameters:" << endl;
  cout << "  VCF file: " << vcfFile << endl;
  cout << "  Map file: " << mapFile << endl;
  cout << "  Output prefix: " << outputPrefix << endl;
  cout << "  Block length: " << L << " cM" << endl;
  cout << "  Block width: " << W << " haplotypes" << endl;
  cout << endl;
  
  ifstream in(vcfFile), rMap(mapFile);
  if (!in.is_open()) {
    cerr << "Error: Cannot open VCF file: " << vcfFile << endl;
    return 1;
  }
  if (!rMap.is_open()) {
    cerr << "Error: Cannot open map file: " << mapFile << endl;
    return 1;
  }
  
  ofstream out(outputPrefix + ".blocks");
  ofstream out_range(outputPrefix + ".ippa", ios::binary);
  
  vector<int> pre1;
  int N = getMAndSiteCount(vcfFile, pre1);
  cout << "Number of sites (N): " << N << endl;
  
  string header = skipMeta(in);
  
  M = 0;
  int startPos = in.tellg();
  string s; getline(in, s);
  int tabs = 0;
  for (int i = 0; i < (int)s.size(); ++i) {
    if (s[i] == '\t') ++tabs;
    if (tabs >= 9 && s[i] == '|') ++M;
  }
  in.seekg(startPos);
  M *= 2;
  
  cout << "Number of haplotypes (M): " << M << endl;
  
  vector<int> invPPA(M);
  vector<string> ID(M);
  stringstream ss(header);
  for (int i = 0; i < 9; ++i) getline(ss, ID[0], '\t');
  for (int i = 0; i < M / 2; ++i) {
    getline(ss, ID[2 * i], '\t');
    ID[2 * i + 1] = ID[2 * i] + "-1";
    ID[2 * i] += "-0";
  }
  
  int site = 0;
  vector<int> pre(M), div(M);
  for (int i = 0; i < M; ++i) pre[i] = pre1[i];
  vector<int> a(M), b(M), d(M), e(M);
  vector<int> positions;
  vector<long double> genetic_map;
  // Replace VLA with vector
  vector<char> s_line(2 * M + 5000);
  
  while (in.getline(s_line.data(), s_line.size())) {
    string position;
    int offset = 0, tabs = 0;
    while (tabs < 9) {
      if (tabs == 1 && s_line[offset] != '\t') position += s_line[offset];
      if (s_line[offset] == '\t') ++tabs;
      ++offset;
    }
    positions.push_back(stoi(position));
    
    int trash;
    long double genetic_pos;
    rMap >> trash >> genetic_pos;
    genetic_map.push_back(genetic_pos);
    
    if (site != 0) {
      int start = -1, maxi = 0, zero = 0, one = 0;
      for (int i = 0; i < M; ++i) {
        if (genetic_map[div[i]] > genetic_map[site] - L) {
          if (i - start >= W && min(zero, one) != 0) {
            out << maxi << ' ' << site - 1 << ' ' << positions[maxi] << ' ' << positions[site - 1] << ' ' << genetic_map[maxi] << ' ' << genetic_map[site - 1] << ' ' << (i - start);
            out << ' ' << start  << ' ' << i-1;
            for (int j = start; j < i; ++j) {
              out << ' ' << ID[pre[j]];
            }
            out << '\n';
          }
          start = i;
          maxi = zero = one = 0;
        }
        else maxi = max(maxi, div[i]);
        if (s_line[offset + 2 * pre[i]] == '0') ++zero;
        else ++one;
      }
      if (M - start >= W && min(zero, one) != 0) {
        out << maxi << ' ' << site - 1 << ' ' << positions[maxi] << ' ' << positions[site - 1] << ' ' << genetic_map[maxi] << ' ' << genetic_map[site - 1] << ' ' << (M - start);
        out << ' ' << start  << ' ' << M - 1;
        for (int j = start; j < M; ++j) {
          out << ' ' << ID[pre[j]];
        }
        out << '\n';
      }
    }
    
    int u = 0, v = 0, p = site + 1, q = site + 1;
    for (int i = 0; i < M; ++i) {
      int id = pre[i];
      if (div[i] > p) p = div[i];
      if (div[i] > q) q = div[i];
      assert(s_line[offset + (id / 2) * 4 + 1] == '|');
      if (s_line[offset + 2 * id] == '0') {
        a[u] = id;
        d[u] = p;
        ++u;
        p = 0;
      }
      else {
        b[v] = id;
        e[v] = q;
        ++v;
        q = 0;
      }
    }
    for (int i = 0; i < u; ++i) {
      pre[i] = a[i];
      div[i] = d[i];
      invPPA[a[i]] = i;
    }
    for (int i = 0; i < v; ++i) {
      pre[u + i] = b[i];
      div[u + i] = e[i];
      invPPA[b[i]] = u+i;
    }
    
    for (int i = 0; i < M; ++i) {
      out_range.write((char*)&invPPA[i], sizeof invPPA[i]);
    }
    
    ++site;
  }
  
  in.close();
  out.close();
  out_range.close();
  
  cout << "Processing completed. Output files:" << endl;
  cout << "  - " << outputPrefix << ".blocks" << endl;
  cout << "  - " << outputPrefix << ".ippa" << endl;
  
  return 0;
}