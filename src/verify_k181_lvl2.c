/* Independent level-2 enumeration for K(1,8,1): reads level-1 distributions (6 cells, index
   a*2+b1) on stdin, writes every level-2 distribution (12 cells, index a*4+2*b1+b2) whose
   level-2 counting inequality 7*M_x + sum of the 4 adjacent cells >= 64 holds, with M_x <= 64.
   Build: gcc -O2 -o verify_k181_lvl2 src/verify_k181_lvl2.c */
#include <stdio.h>
/* cells a*4+2*b1+b2; coefficient 7 on own cell, 1 on cells differing in one fixed coordinate */
int main(){int v[6];long n=0,nv=0;
 while(scanf("%d %d %d %d %d %d",&v[0],&v[1],&v[2],&v[3],&v[4],&v[5])==6){nv++;
  int s[6],w[12];
  for(s[0]=0;s[0]<=v[0];s[0]++)for(s[1]=0;s[1]<=v[1];s[1]++)for(s[2]=0;s[2]<=v[2];s[2]++)
  for(s[3]=0;s[3]<=v[3];s[3]++)for(s[4]=0;s[4]<=v[4];s[4]++)for(s[5]=0;s[5]<=v[5];s[5]++){
   int ok=1;
   for(int i=0;i<6;i++){w[2*i]=s[i];w[2*i+1]=v[i]-s[i];}
   for(int c=0;c<12&&ok;c++){ if(w[c]>64){ok=0;break;}
     int a=c/4,x=c%4,tot=7*w[c]+w[a*4+(x^1)]+w[a*4+(x^2)];
     for(int a2=0;a2<3;a2++) if(a2!=a) tot+=w[a2*4+x];
     if(tot<64) ok=0;}
   if(ok){n++;for(int c=0;c<12;c++)printf("%d%c",w[c],c==11?'\n':' ');}
  }}
 fprintf(stderr,"level-1: %ld, level-2: %ld\n",nv,n);return 0;}
