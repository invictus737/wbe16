/* SPDX-License-Identifier: GPL-3.0-or-later OR LicenseRef-WBE16-Commercial
 * Copyright (C) 2026 Cristian Termure (YO3TCO) <yo3tco@gmail.com>. See NOTICE and COMMERCIAL.md */
/* wbe16tool enc in.wav out.wbe16 | dec in.wbe16 out.wav [flags] | rt in.wav out.wav | dump list out_prefix */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "wbe16.h"
#ifndef WBE16_FIXED
#include "wbe16_int.h"
static FILE*df[8];static void dmp(int k,const float*v,int n){fwrite(v,4,n,df[k]);}
#endif
#ifdef WBE16_FIXED
static int32_t scr[(WBE16_ENC_SCRATCH>WBE16_DEC_SCRATCH?WBE16_ENC_SCRATCH:WBE16_DEC_SCRATCH)/4];
#define wbe16_encode(e,x,b) wbe16_encode(e,x,b,scr)
#define wbe16_decode(d,b,s,l,y) wbe16_decode(d,b,s,l,y,scr)
static wbe16_enc*wbe16_enc_new(void){wbe16_enc*e=malloc(wbe16_enc_size());wbe16_enc_init(e);
#ifdef LOW
 wbe16_enc_complexity(e,0);
#endif
 return e;}
static wbe16_dec*wbe16_dec_new(void){wbe16_dec*d=malloc(wbe16_dec_size());wbe16_dec_init(d);return d;}
#endif
static int16_t*rd(const char*f,int*n){FILE*g=fopen(f,"rb");if(!g){perror(f);exit(1);}uint8_t h[12];if(fread(h,1,12,g)!=12||memcmp(h,"RIFF",4)){fprintf(stderr,"%s: not a WAV file\n",f);exit(1);}
 int16_t*x=0;*n=0;while(fread(h,1,8,g)==8){uint32_t l=h[4]|h[5]<<8|h[6]<<16|(uint32_t)h[7]<<24;if(!memcmp(h,"fmt ",4)){uint8_t q[64];if(l>64||fread(q,1,l,g)!=l)exit(1);int sr=q[4]|q[5]<<8|q[6]<<16;if(q[2]!=1||sr!=16000||q[14]!=16){fprintf(stderr,"%s: need 16 kHz mono 16-bit\n",f);exit(1);}}
  else if(!memcmp(h,"data",4)){x=malloc(l+4);*n=(int)fread(x,2,l/2,g);break;}else fseek(g,l+(l&1),SEEK_CUR);}fclose(g);if(!x){fprintf(stderr,"%s: no audio data\n",f);exit(1);}return x;}
static void wr(const char*f,const int16_t*x,int n){FILE*g=fopen(f,"wb");uint32_t d=n*2,r=36+d;uint8_t h[44]="RIFF....WAVEfmt \20\0\0\0\1\0\1\0\x80\x3e\0\0\0\x7d\0\0\2\0\20\0data";for(int i=0;i<4;i++){h[4+i]=r>>8*i;h[40+i]=d>>8*i;}fwrite(h,1,44,g);fwrite(x,2,n,g);fclose(g);}
int main(int c,char**v){if(c<4){fprintf(stderr,"usage: wbe16tool enc in.wav out.wbe16 | dec in.wbe16 out.wav [flags] | rt in.wav out.wav\n");return 1;}
 int16_t o[WBE16_SAMPLES];uint8_t b[WBE16_BYTES];int n;
#ifndef WBE16_FIXED
for(int i=0;i<8;i++){char k[4]={'X','0'+i,0};if(getenv(k))wbe16_x[i]=atof(getenv(k));k[0]='N';if(i<4&&getenv(k))wbe16_n[i]=atof(getenv(k));k[0]='Y';if(i<4&&getenv(k))wbe16_y[i]=atof(getenv(k));}
 if(getenv("SK"))wbe16_soft_k=atof(getenv("SK"));if(getenv("NOSOFT"))wbe16_soft_on=0;wbe16_raw_lo=getenv("RAWLO")!=0;wbe16_raw_hi=getenv("RAWHI")!=0;if(getenv("NOPF"))wbe16_cfg_pf=0;if(getenv("RAWLSF"))wbe16_raw_lsf=1;if(getenv("RAWGAIN"))wbe16_raw_gain=1;
 if(!strcmp(v[1],"dump")){for(int i=0;i<7;i++){char s[300];sprintf(s,"%s.%d",v[3],i);df[i]=fopen(s,"wb");}wbe16_dump=dmp;FILE*l=fopen(v[2],"r");char s[400];float gn;while(fscanf(l,"%399s %f",s,&gn)==2){int16_t*x=rd(s,&n);for(int i=0;i<n;i++){float y=x[i]*gn;x[i]=y>32767?32767:y<-32768?-32768:y;}wbe16_enc*e=wbe16_enc_new();wbe16_dec*dd=wbe16_dec_new();int pr=getenv("PAIRS")!=0;for(int i=0;i+WBE16_SAMPLES<=n;i+=WBE16_SAMPLES){wbe16_encode(e,x+i,b);if(pr)wbe16_decode(dd,b,0,0,o);}free(e);free(dd);free(x);}return 0;}
#endif
 if(!strcmp(v[1],"enc")){int16_t*x=rd(v[2],&n);FILE*g=fopen(v[3],"wb");wbe16_enc*e=wbe16_enc_new();for(int i=0;i<n;i+=WBE16_SAMPLES){int16_t t[WBE16_SAMPLES]={0};memcpy(t,x+i,2*(n-i<WBE16_SAMPLES?n-i:WBE16_SAMPLES));wbe16_encode(e,t,b);fwrite(b,1,WBE16_BYTES,g);}fclose(g);return 0;}
 if(!strcmp(v[1],"dec")){FILE*g=fopen(v[2],"rb");if(!g){perror(v[2]);return 1;}FILE*q=c>4?fopen(v[4],"rb"):0,*sf=c>5?fopen(v[5],"rb"):0;int16_t*y=0;int m=0;if((c>4&&!q)||(c>5&&!sf)){fprintf(stderr,"cannot open the flags or soft file\n");return 1;}wbe16_dec*d=wbe16_dec_new();while(fread(b,1,WBE16_BYTES,g)==WBE16_BYTES){int fl=q?fgetc(q):1,l=fl==1?0:fl==2?2:1;int8_t so[WBE16_BITS];int hs=sf&&fread(so,1,WBE16_BITS,sf)==WBE16_BITS;wbe16_decode(d,b,hs?so:0,l,o);y=realloc(y,2*(m+WBE16_SAMPLES));memcpy(y+m,o,sizeof o);m+=WBE16_SAMPLES;}wr(v[3],y,m);return 0;}
 if(!strcmp(v[1],"rt")){int16_t*x=rd(v[2],&n);wbe16_enc*e=wbe16_enc_new();wbe16_dec*d=wbe16_dec_new();int m=(n+WBE16_SAMPLES-1)/WBE16_SAMPLES+1;int16_t*y=malloc(2*m*WBE16_SAMPLES);for(int i=0;i<m;i++){int16_t t[WBE16_SAMPLES]={0};int k=n-i*WBE16_SAMPLES;if(k>0)memcpy(t,x+i*WBE16_SAMPLES,2*(k<WBE16_SAMPLES?k:WBE16_SAMPLES));wbe16_encode(e,t,b);wbe16_decode(d,b,0,0,y+i*WBE16_SAMPLES);}wr(v[3],y,m*WBE16_SAMPLES);return 0;}
 return 1;}
