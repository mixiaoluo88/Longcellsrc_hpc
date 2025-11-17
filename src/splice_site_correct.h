#include <Rcpp.h>
#include <string>
#include <algorithm>
#include <vector>
#include <unordered_map>
#include <unordered_set>
using namespace Rcpp;
using namespace std;

string getSubString(const string& strValue,const string& startChar,const string& endChar);
bool isin(const string element,const StringVector vec);
// 高效 O(1) 成员检查所需的构建与查询接口（推荐在热点路径使用）
std::unordered_set<std::string> make_hashset(const StringVector& vec);
bool isin(const std::string& element, const std::unordered_set<std::string>& set);

map<std::string, int> isoform_count(vector<string> isoform,const string sep);
vector<string> splice_site_cpp(const string& input, const string& delimiters);
unordered_map<string, int> splice_site_count_cpp(vector<string> isoform,
                                                   const string split,const string sep);


List splice_site_table_cpp(vector<string> isoform,
                           const string split = "|",const string sep = ",",
                           const int splice_site_thresh = 10);

List splice_site_table_cpp_parallel(vector<string> isoform,
                                    const string split, const string sep,
                                    const int splice_site_thresh, int cores);
unordered_map<string, int> splice_site_count_cpp_parallel(vector<string> isoform,
                                                          const string split, const string sep, int cores);

LogicalMatrix matrix_xor(IntegerMatrix mat);
