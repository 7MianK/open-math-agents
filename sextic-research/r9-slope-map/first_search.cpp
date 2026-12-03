#include <algorithm>
#include <iostream>
#include <fstream>
#include <numeric>
#include <string>
#include <vector>

struct Table {
    int modulus;
    std::vector<std::string> allowed;
};
int main(int argc,char** argv) {
    if (argc!=2 && argc!=3) return 2;
    int limit=std::stoi(argv[1]), modulus;
    std::vector<Table> tables;
    while (std::cin >> modulus) {
        Table t{modulus, std::vector<std::string>(modulus)};
        for (auto& row:t.allowed) {
            if (!(std::cin>>row) || row.size()!=size_t(modulus)) return 3;
        }
        tables.push_back(t);
    }
    if (tables.empty()) return 4;
    const int step=tables.front().modulus;
    std::vector<int> denominators;
    if (argc==3) {
        std::ifstream input(argv[2]);
        int b;
        while (input>>b) denominators.push_back(b);
        if (denominators.empty()) return 5;
    } else {
        for (int b=1;b<=limit;++b) denominators.push_back(b);
    }
    for (int b:denominators) {
        std::vector<const std::string*> rows;
        for (auto& t: tables) rows.push_back(&t.allowed[b%t.modulus]);
        for(int start=1;start<=step;++start) {
            if ((*rows[0])[start%step]!='1') continue;
            for(int a=start;a<=limit;a+=step) {
                bool ok=true;
                for(size_t j=1;j<tables.size();++j)
                    if ((*rows[j])[a%tables[j].modulus]!='1'){ok=false;break;}
                if (ok && std::gcd(a,b)==1) std::cout<<a<<" "<<b<<"\n";
            }
        }
    }
}
