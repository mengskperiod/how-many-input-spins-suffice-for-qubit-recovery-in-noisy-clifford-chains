#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

// Each of the three low bits tracks one Pauli experiment. Iterate physical CZ
// bonds, then onsite S (U_HS only) and H. The arrays index individual sites.
using Counts = std::array<std::uint64_t,3>;

std::vector<Counts> trace(int steps, bool phase, bool encoded) {
    const int center=2*steps+3;
    const int length=2*center+3;
    std::vector<unsigned char> x(length), z(length);
    if(encoded) {
        // axes 0,1,2 mean X0 Z1, Z0 Z2, and their product.
        x[center]=5;
        z[center]=6;
        z[center+1]=5;
        z[center+2]=6;
    } else {
        // axes 0,1,2 mean X, Z, Y.
        x[center]=5;
        z[center]=6;
    }
    Counts accumulated={};
    std::vector<Counts> weights(1,accumulated);
    for(int s=1;s<=steps;s++) {
        const int left=center-2*s, right=center+2+2*s;
        for(int radius : {1,2}) {
            for(int j=left;j+radius<=right;j++) {
                z[j] ^= x[j+radius];
                z[j+radius] ^= x[j];
            }
        }
        for(int j=left;j<=right;j++) {
            if(phase) z[j] ^= x[j];
            std::swap(x[j],z[j]);
            const unsigned char used=x[j] | z[j];
            for(int axis=0;axis<3;axis++) accumulated[axis]+=(used>>axis)&1;
        }
        weights.push_back(accumulated);
    }
    return weights;
}

int main(int argc,char** argv) {
    int t=argc>1?std::stoi(argv[1]):256;
    if(t<1 || t>50000) return 1;
    auto h=trace(t,false,false),hs=trace(t,true,false),h3=trace(t,false,true);
    std::cout<<"t,U_H_1_X,U_H_1_Z,U_H_1_Y,U_HS_1_X,U_HS_1_Z,U_HS_1_Y,U_H_3_P,U_H_3_Q,U_H_3_R\n";
    for(int s=1;s<=t;s++) {
        std::cout<<s;
        for(const auto* curve : {&h,&hs,&h3}) {
            for(auto value:(*curve)[s]) std::cout<<','<<value;
        }
        std::cout<<'\n';
    }
}
