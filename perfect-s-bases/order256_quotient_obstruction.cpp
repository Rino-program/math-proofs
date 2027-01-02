// Exhaustive multiset-relaxation obstructions for Q10 (order 256, s=4, m=9).
//
// If G has a perfect restricted 4-basis A of size 9 and H is a quotient of G,
// then the image multiset of A in H has restricted subset sums of size <=4
// covering every element of H exactly 256/|H| times.
//
// This program proves that the following groups H admit no such 9-multiset:
//   order 64  (target 4): Z_64, Z_32 x Z_2, Z_16 x Z_4, Z_8 x Z_8
//   order 128 (target 2): Z_16 x Z_2^3, Z_8 x Z_4 x Z_2^2, Z_4^3 x Z_2
//
// Method: direct enumeration of all multisets for the three order-16 quotient
// types Z_16, Z_8 x Z_2, Z_4^2, followed by exhaustive lifting along explicit
// index-2 quotient maps (generate every preimage choice for all nine entries,
// deduplicate sorted multisets, and check the exact uniform coverage).
//
// Compile: g++ -O3 -std=c++17 order256_quotient_obstruction.cpp -o order256_quotient_obstruction.exe
#include <bits/stdc++.h>
using namespace std;
using Arr = array<int,9>;

struct Group {
    vector<int> ord;
    int n=1, r=0;
    vector<int> stride, coords, addT;
    void build(vector<int> o){
        ord=o; r=(int)o.size(); n=1; stride.assign(r,0);
        for(int i=0;i<r;i++){ stride[i]=n; n*=o[i]; }
        coords.assign(n*r,0);
        for(int x=0;x<n;x++){
            int t=x;
            for(int i=0;i<r;i++){ coords[x*r+i]=t%o[i]; t/=o[i]; }
        }
        addT.assign(n*n,0);
        for(int a=0;a<n;a++) for(int b=0;b<n;b++){
            int idx=0;
            for(int i=0;i<r;i++){
                int c=(coords[a*r+i]+coords[b*r+i])%o[i];
                idx+=c*stride[i];
            }
            addT[a*n+b]=idx;
        }
    }
    int encode(const vector<int>& c) const {
        int idx=0; for(int i=0;i<r;i++) idx+=c[i]*stride[i]; return idx;
    }
};

vector<array<int,4>> subIdx;
vector<int> subLen;
void initSubsets(){
    auto add=[&](initializer_list<int> l){
        array<int,4> a{0,0,0,0}; int k=0; for(int x:l) a[k++]=x;
        subIdx.push_back(a); subLen.push_back(k);
    };
    for(int i=0;i<9;i++) add({i});
    for(int i=0;i<9;i++) for(int j=i+1;j<9;j++) add({i,j});
    for(int i=0;i<9;i++) for(int j=i+1;j<9;j++) for(int k=j+1;k<9;k++) add({i,j,k});
    for(int i=0;i<9;i++) for(int j=i+1;j<9;j++) for(int k=j+1;k<9;k++) for(int l=k+1;l<9;l++) add({i,j,k,l});
}

// Exact test that the 255 nonempty restricted subset sums of the 9-multiset v
// cover each element of G exactly 256/|G| times (along with the empty sum 0).
bool uniformCheck(const Group& G, const Arr& v){
    int n=G.n, target=256/n;
    unsigned char cnt[256];
    memset(cnt,0,n);
    cnt[0]=1;
    const int* ad=G.addT.data();
    for(size_t si=0; si<subIdx.size(); ++si){
        const auto& ix=subIdx[si]; int len=subLen[si];
        int s;
        if(len==1) s=v[ix[0]];
        else if(len==2) s=ad[v[ix[0]]*n+v[ix[1]]];
        else if(len==3){ s=ad[v[ix[0]]*n+v[ix[1]]]; s=ad[s*n+v[ix[2]]]; }
        else { s=ad[v[ix[0]]*n+v[ix[1]]]; s=ad[s*n+v[ix[2]]]; s=ad[s*n+v[ix[3]]]; }
        if(++cnt[s] > target) return false;
    }
    return true; // 256 total sums = target * n, and all counts <= target
}

// Direct enumeration of all multisets for a group of order 16.
vector<Arr> directMultisets(const Group& G){
    vector<Arr> out; Arr cur{};
    function<void(int,int,int)> rec=[&](int st,int left,int pos){
        if(left==0){ if(uniformCheck(G,cur)) out.push_back(cur); return; }
        for(int v=st;v<G.n;v++){ cur[pos]=v; rec(v,left-1,pos+1); }
    };
    rec(0,9,0);
    sort(out.begin(),out.end());
    out.erase(unique(out.begin(),out.end()),out.end());
    return out;
}

// Quotient H -> Q obtained by reducing factor idx (order > 2) to half its order,
// or deleting it if its order is 2.  Returns phi[H element] = Q element.
vector<int> buildQuotient(const Group& H, int idx, Group& Q){
    vector<int> qo=H.ord;
    bool del=(qo[idx]==2);
    if(del) qo.erase(qo.begin()+idx); else qo[idx]/=2;
    Q.build(qo);
    vector<int> phi(H.n);
    for(int x=0;x<H.n;x++){
        vector<int> qc(Q.r);
        for(int j=0;j<Q.r;j++){
            int hi=(del && j>=idx)? j+1 : j;
            int val=H.coords[x*H.r+hi];
            if(!del && j==idx) val%=Q.ord[j];
            qc[j]=val;
        }
        phi[x]=Q.encode(qc);
    }
    return phi;
}

// Lift all multisets in qs (elements of Q) to H along phi and return all unique
// sorted H-multisets that pass uniformCheck.  Requires kernel size 2.
vector<Arr> liftUnique(const Group& H, const Group& Q, const vector<Arr>& qs,
                       const vector<int>& phi, long long& checkedDistinct){
    vector<vector<int>> pre(Q.n);
    for(int x=0;x<H.n;x++) pre[phi[x]].push_back(x);
    for(int q=0;q<Q.n;q++){
        if(pre[q].size()!=2){ fprintf(stderr,"kernel is not order 2\n"); exit(1); }
    }
    set<Arr> res;
    checkedDistinct=0;
    for(const auto& q:qs){
        for(int mask=0;mask<512;mask++){
            Arr v;
            for(int i=0;i<9;i++) v[i]=pre[q[i]][(mask>>i)&1];
            sort(v.begin(),v.end());
            if(res.count(v)) continue;
            checkedDistinct++;
            if(uniformCheck(H,v)) res.insert(v);
        }
    }
    return vector<Arr>(res.begin(),res.end());
}

// Sanity-check one multiset back in its own group.
void verifyMultisets(const Group& G, const vector<Arr>& v){
    for(const auto& a:v) if(!uniformCheck(G,a)){ fprintf(stderr,"internal check failed\n"); exit(1); }
}

int main(){
    initSubsets();
    vector<int> O16={16}, O8x2={8,2}, O4x4={4,4};
    Group G16, G8x2, G4x4;
    G16.build(O16); G8x2.build(O8x2); G4x4.build(O4x4);
    auto s16=directMultisets(G16);
    auto s8x2=directMultisets(G8x2);
    auto s4x4=directMultisets(G4x4);
    verifyMultisets(G16,s16); verifyMultisets(G8x2,s8x2); verifyMultisets(G4x4,s4x4);
    printf("order16 unique multisets: Z16=%zu Z8xZ2=%zu Z4xZ4=%zu\n",
           s16.size(), s8x2.size(), s4x4.size());
    if(s16.size()!=88 || s8x2.size()!=424 || s4x4.size()!=996) return 1;

    long long checked;
    // q32 lists
    Group G32; G32.build({32});
    Group Q16; vector<int> phi32=buildQuotient(G32,0,Q16);
    auto s32=liftUnique(G32,Q16,s16,phi32,checked);
    printf("Z32: %zu (checked %lld unique lifts)\n",s32.size(),checked);
    if(s32.size()!=64) return 1;

    Group G8x4; G8x4.build({8,4});
    Group Q8x2; vector<int> phi8x4=buildQuotient(G8x4,1,Q8x2);
    auto s8x4=liftUnique(G8x4,Q8x2,s8x2,phi8x4,checked);
    printf("Z8xZ4: %zu (checked %lld)\n",s8x4.size(),checked);
    if(s8x4.size()!=1472) return 1;

    Group G4x4x2; G4x4x2.build({4,4,2});
    Group Q4x4; vector<int> phi4x4x2=buildQuotient(G4x4x2,2,Q4x4);
    auto s4x4x2=liftUnique(G4x4x2,Q4x4,s4x4,phi4x4x2,checked);
    printf("Z4xZ4xZ2: %zu (checked %lld)\n",s4x4x2.size(),checked);
    if(s4x4x2.size()!=13104) return 1;

    Group G16x2; G16x2.build({16,2});
    Group Q16b; vector<int> phi16x2=buildQuotient(G16x2,1,Q16b);
    auto s16x2=liftUnique(G16x2,Q16b,s16,phi16x2,checked);
    printf("Z16xZ2: %zu (checked %lld)\n",s16x2.size(),checked);
    if(s16x2.size()!=416) return 1;

    Group G16x2x2; G16x2x2.build({16,2,2});
    Group Q16x2b; vector<int> phi16x2x2=buildQuotient(G16x2x2,2,Q16x2b);
    auto s16x2x2=liftUnique(G16x2x2,Q16x2b,s16x2,phi16x2x2,checked);
    printf("Z16xZ2xZ2: %zu (checked %lld)\n",s16x2x2.size(),checked);
    if(s16x2x2.size()!=1024) return 1;

    Group G8x4x2; G8x4x2.build({8,4,2});
    Group Q8x4; vector<int> phi8x4x2=buildQuotient(G8x4x2,2,Q8x4);
    auto s8x4x2=liftUnique(G8x4x2,Q8x4,s8x4,phi8x4x2,checked);
    printf("Z8xZ4xZ2: %zu (checked %lld)\n",s8x4x2.size(),checked);
    if(s8x4x2.size()!=4864) return 1;

    Group G4x4x4; G4x4x4.build({4,4,4});
    Group Q4x4x2; vector<int> phi4x4x4=buildQuotient(G4x4x4,2,Q4x4x2);
    auto s4x4x4=liftUnique(G4x4x4,Q4x4x2,s4x4x2,phi4x4x4,checked);
    printf("Z4xZ4xZ4: %zu (checked %lld)\n",s4x4x4.size(),checked);
    if(s4x4x4.size()!=16128) return 1;

    // Final no-multiset checks
    struct Test { vector<int> ord; int qidx; const vector<Arr>* src; const char* name; };
    Group G64; G64.build({64}); Group Q32; auto p64=buildQuotient(G64,0,Q32);
    auto r64=liftUnique(G64,Q32,s32,p64,checked);
    printf("NO-CHECK H=Z64: solutions=%zu (checked %lld)\n",r64.size(),checked);
    if(!r64.empty()) return 1;

    Group G32x2; G32x2.build({32,2}); Group Q32x2; auto p32x2=buildQuotient(G32x2,1,Q32x2);
    auto r32x2=liftUnique(G32x2,Q32x2,s32,p32x2,checked);
    printf("NO-CHECK H=Z32xZ2: solutions=%zu (checked %lld)\n",r32x2.size(),checked);
    if(!r32x2.empty()) return 1;

    Group G16x4; G16x4.build({16,4}); Group Q16x2; auto p16x4=buildQuotient(G16x4,1,Q16x2);
    auto r16x4=liftUnique(G16x4,Q16x2,s16x2,p16x4,checked);
    printf("NO-CHECK H=Z16xZ4: solutions=%zu (checked %lld)\n",r16x4.size(),checked);
    if(!r16x4.empty()) return 1;

    Group G8x8; G8x8.build({8,8}); Group Q8x4b; auto p8x8=buildQuotient(G8x8,1,Q8x4b);
    auto r8x8=liftUnique(G8x8,Q8x4b,s8x4,p8x8,checked);
    printf("NO-CHECK H=Z8xZ8: solutions=%zu (checked %lld)\n",r8x8.size(),checked);
    if(!r8x8.empty()) return 1;

    Group G16x2x2x2; G16x2x2x2.build({16,2,2,2}); Group Q16x2x2b; auto p16x2x2x2=buildQuotient(G16x2x2x2,3,Q16x2x2b);
    auto r16x2x2x2=liftUnique(G16x2x2x2,Q16x2x2b,s16x2x2,p16x2x2x2,checked);
    printf("NO-CHECK H=Z16xZ2^3: solutions=%zu (checked %lld)\n",r16x2x2x2.size(),checked);
    if(!r16x2x2x2.empty()) return 1;

    Group G8x4x2x2; G8x4x2x2.build({8,4,2,2}); Group Q8x4x2; auto p8x4x2x2=buildQuotient(G8x4x2x2,3,Q8x4x2);
    auto r8x4x2x2=liftUnique(G8x4x2x2,Q8x4x2,s8x4x2,p8x4x2x2,checked);
    printf("NO-CHECK H=Z8xZ4xZ2^2: solutions=%zu (checked %lld)\n",r8x4x2x2.size(),checked);
    if(!r8x4x2x2.empty()) return 1;

    Group G4x4x4x2; G4x4x4x2.build({4,4,4,2}); Group Q4x4x4; auto p4x4x4x2=buildQuotient(G4x4x4x2,3,Q4x4x4);
    auto r4x4x4x2=liftUnique(G4x4x4x2,Q4x4x4,s4x4x4,p4x4x4x2,checked);
    printf("NO-CHECK H=Z4^3xZ2: solutions=%zu (checked %lld)\n",r4x4x4x2.size(),checked);
    if(!r4x4x4x2.empty()) return 1;

    printf("ALL QUOTIENT OBSTRUCTIONS VERIFIED\n");
    return 0;
}
