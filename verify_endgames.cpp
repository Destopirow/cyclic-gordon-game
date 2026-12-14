#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <algorithm>
using namespace std;

static int p;
static uint32_t allbits;

static int sg(uint32_t D,uint32_t A){
    uint32_t options=D&A;
    unsigned seen=0;
    while(options){
        int d=__builtin_ctz(options);options&=options-1;
        const auto d_bit=uint32_t(1)<<d;
        const uint32_t Aleft=A^d_bit;
        // Literal: subtract the player's chosen displacement d from every
        // old unvisited position other than the one just used.
        const uint32_t shifted=((Aleft>>d)|(Aleft<<(p-d)))&allbits;
        seen|=1u<<sg(D^d_bit,shifted);
    }
    int v=0;
    while(seen>>v&1u)++v;
    return v;
}
static void candidates(int n,int start,uint32_t chosen,uint32_t D,
                       uint32_t allowed,array<uint64_t,5>& histogram){
    if(n==0){
        const int g=sg(D,chosen);
        assert(g<5);
        ++histogram[g];return;
    }
    for(int j=start;j<p;++j)if((allowed>>j&1u)&&p-j>=n)
      candidates(n-1,j+1,chosen|(1u<<j),D,allowed,histogram);
}
static void hist(int r,int n,int start,int sum,uint32_t D,array<uint64_t,5>&ans){
    if(n==0){
        const uint32_t allowed=allbits&~(1u|(1u<<(sum%p)));
        candidates(r,1,0,D,allowed,ans);
        return;
    }
    for(int d=start;d<p&&p-d>=n;++d)
      hist(r,n-1,d+1,sum+d,D|(1u<<d),ans);
}
int main(){
   const vector<pair<int,array<array<uint64_t,5>,4>>> known={
       {7, {{{30,0,0,0,0},{54,111,0,0,0},{122,44,54,0,0},{30,45,18,12,0}}}},
       {11,{{{90,0,0,0,0},{980,685,0,0,0},{5830,3860,750,0,0},{10220,10610,7020,290,0}}}},
       {17,{{{240,0,0,0,0},{9464,3256,0,0,0},{163152,90304,4704,0,0},{1248108,1022596,261504,1232,0}}}}
   };
   for(const auto& [prime,expected]:known){
     p=prime; allbits=(1u<<p)-1;
     for(int r=1;r<=4;r++){
       array<uint64_t,5> ans{};
       hist(r,r,1,0,0,ans);
       cout<<"p="<<p<<", r="<<r<<" :";
       for(uint64_t x:ans)cout<<" "<<x;
       cout<<endl;
       assert(ans==expected[r-1]);
     }
   }
}

