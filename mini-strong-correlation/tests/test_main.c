#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <complex.h>
#include <assert.h>

#include "hubbard.h"
#include "mott.h"
#include "heisenberg.h"
#include "dmft.h"
#include "correlation.h"

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s ... ", #name); if (test_##name()) { printf("PASSED\n"); tests_passed++; } else { printf("FAILED\n"); } } while(0)

static int test_hubbard_create(void) {
    hubbard_params_t p = hubbard_params_create(4,1.0,8.0,HUBBARD_LATTICE_1D_CHAIN,HUBBARD_BC_PERIODIC);
    assert(p.n_sites==4); assert(fabs(p.t_hop-1.0)<1e-10); assert(fabs(p.U_int-8.0)<1e-10);
    assert(p.lattice==HUBBARD_LATTICE_1D_CHAIN); return 1;
}
static int test_hubbard_disp_1d(void) {
    hubbard_params_t p = hubbard_params_create(4,1.0,0.0,HUBBARD_LATTICE_1D_CHAIN,HUBBARD_BC_PERIODIC);
    double e0=hubbard_dispersion(&p,0.0,0.0); assert(fabs(e0+2.0)<1e-10);
    double ep=hubbard_dispersion(&p,M_PI,0.0); assert(fabs(ep-2.0)<1e-10); return 1;
}
static int test_hubbard_disp_2d(void) {
    hubbard_params_t p=hubbard_params_create(4,1.0,0.0,HUBBARD_LATTICE_2D_SQUARE,HUBBARD_BC_PERIODIC);
    p.dim_x=2;p.dim_y=2;
    double e00=hubbard_dispersion(&p,0.0,0.0); assert(fabs(e00+4.0)<1e-10);
    double epp=hubbard_dispersion(&p,M_PI,M_PI); assert(fabs(epp-4.0)<1e-10); return 1;
}
static int test_hubbard_bw_1d(void) {
    hubbard_params_t p=hubbard_params_create(4,1.0,0.0,HUBBARD_LATTICE_1D_CHAIN,HUBBARD_BC_PERIODIC);
    double W=hubbard_bandwidth(&p); assert(fabs(W-4.0)<0.2); return 1;
}
static int test_hubbard_bw_2d(void) {
    hubbard_params_t p=hubbard_params_create(4,1.0,0.0,HUBBARD_LATTICE_2D_SQUARE,HUBBARD_BC_PERIODIC);
    p.dim_x=2;p.dim_y=2; double W=hubbard_bandwidth(&p); assert(fabs(W-8.0)<0.5); return 1;
}
static int test_hubbard_dos(void) {
    hubbard_params_t p=hubbard_params_create(4,1.0,0.0,HUBBARD_LATTICE_1D_CHAIN,HUBBARD_BC_PERIODIC);
    double dos=hubbard_dos_fermi_level(&p,500); assert(dos>0.05 && dos<5.0); return 1;
}
static int test_hubbard_dim(void) {
    assert(hubbard_basis_dimension(4,2,2)==6); assert(hubbard_basis_dimension(6,3,3)==20); return 1;
}
static int test_hubbard_basis(void) {
    unsigned long dim=hubbard_basis_dimension(4,2,2);
    hubbard_basis_state_t*b=calloc(dim,sizeof(hubbard_basis_state_t));
    int n=hubbard_generate_basis(4,2,2,b); assert((unsigned long)n==dim);
    for(unsigned long i=0;i<dim;i++){
        assert(b[i].n_sites==4);assert(b[i].n_up==2);assert(b[i].n_down==2);
        int cu=0,cd=0;for(int s=0;s<4;s++){if(b[i].occ_bits[2*s])cu++;if(b[i].occ_bits[2*s+1])cd++;}
        assert(cu==2);assert(cd==2);
    }
    hubbard_free_basis(b,(int)dim);free(b);return 1;
}
static int test_hubbard_site(void) {
    hubbard_basis_state_t s;s.n_sites=2;s.n_up=1;s.n_down=1;
    s.occ_bits=calloc(4,sizeof(int));
    s.occ_bits[0]=1;s.occ_bits[3]=1;
    assert(hubbard_get_site_state(&s,0)==HUBBARD_SITE_UP);
    assert(hubbard_get_site_state(&s,1)==HUBBARD_SITE_DOWN);
    free(s.occ_bits);return 1;
}
static int test_hubbard_ph(void) {
    hubbard_params_t p=hubbard_params_create(4,1.0,8.0,HUBBARD_LATTICE_1D_CHAIN,HUBBARD_BC_PERIODIC);
    hubbard_params_t ph;hubbard_particle_hole_transform(&p,&ph);
    assert(fabs(ph.mu-4.0)<1e-10);assert(fabs(ph.U_int-8.0)<1e-10);return 1;
}
static int test_hubbard_half(void) {
    hubbard_params_t p=hubbard_params_create(4,1.0,8.0,HUBBARD_LATTICE_1D_CHAIN,HUBBARD_BC_PERIODIC);
    p.n_electrons=8;assert(hubbard_is_half_filling(&p)==1);
    p.n_electrons=6;assert(hubbard_is_half_filling(&p)==0);return 1;
}
static int test_hubbard_sex(void) {
    hubbard_params_t p=hubbard_params_create(4,1.0,8.0,HUBBARD_LATTICE_1D_CHAIN,HUBBARD_BC_PERIODIC);
    double J=hubbard_superexchange_J(&p);assert(fabs(J-0.5)<1e-10);return 1;
}
static int test_hubbard_gutz(void) {
    double gt=hubbard_gutzwiller_g_t(0.1);assert(fabs(gt-0.181818)<0.01);
    double gJ=hubbard_gutzwiller_g_J(0.1);assert(fabs(gJ-3.305785)<0.01);
    assert(fabs(hubbard_gutzwiller_g_t(0.0))<1e-10);return 1;
}
static int test_mott_ratio(void) {
    hubbard_params_t p=hubbard_params_create(4,1.0,10.0,HUBBARD_LATTICE_1D_CHAIN,HUBBARD_BC_PERIODIC);
    double r=mott_criterion_ratio(&p);assert(r>2.0&&r<3.0);return 1;
}
static int test_br_uc(void) {
    hubbard_params_t p=hubbard_params_create(4,1.0,0.0,HUBBARD_LATTICE_2D_SQUARE,HUBBARD_BC_PERIODIC);
    p.dim_x=2;p.dim_y=2;double Uc=mott_brinkman_rice_Uc(&p,200);
    assert(Uc>0.0&&Uc<30.0);return 1;
}
static int test_cgap(void) {
    hubbard_params_t p=hubbard_params_create(4,1.0,10.0,HUBBARD_LATTICE_1D_CHAIN,HUBBARD_BC_PERIODIC);
    double gap=mott_charge_gap_exact(&p,50);assert(gap>0.0);return 1;
}
static int test_zsa(void) {
    zsa_classification_t z1=mott_zsa_classify(8.0,3.0,1.0);assert(z1.type==CHARGE_TRANSFER);
    zsa_classification_t z2=mott_zsa_classify(3.0,6.0,1.0);assert(z2.type==MOTT_INSULATOR);return 1;
}
static int test_heis_par(void) {
    heisenberg_params_t hp=heisenberg_params_create(8,1.0,SPIN_HALF,HEISENBERG_LATTICE_CHAIN);
    assert(hp.n_sites==8);assert(fabs(hp.J_exchange-1.0)<1e-10);return 1;
}
static int test_heis_sv(void) {
    assert(fabs(heisenberg_spin_value(SPIN_HALF)-0.5)<1e-10);
    assert(fabs(heisenberg_spin_value(SPIN_ONE)-1.0)<1e-10);return 1;
}
static int test_heis_bs(void) {
    int d=heisenberg_generate_basis_Sz(4,0,NULL);assert(d==6);
    heisenberg_spin_state_t*b=malloc(d*sizeof(heisenberg_spin_state_t));
    int n=heisenberg_generate_basis_Sz(4,0,b);assert(n==6);
    for(int i=0;i<6;i++){int up=0;for(int s=0;s<4;s++)if(b[i].spin[s]==1)up++;assert(up==2);}
    for(int i=0;i<6;i++)free(b[i].spin);free(b);return 1;
}
static int test_heis_gs(void) {
    heisenberg_params_t hp=heisenberg_params_create(4,1.0,SPIN_HALF,HEISENBERG_LATTICE_CHAIN);
    double E0=heisenberg_lanczos_gs_energy(&hp,10,NULL);assert(E0<-1.0);return 1;
}
static int test_heis_tn(void) {
    heisenberg_params_t hp=heisenberg_params_create(4,1.0,SPIN_HALF,HEISENBERG_LATTICE_SQUARE);
    double TN=heisenberg_neel_temperature_mean_field(&hp);assert(fabs(TN-2.0)<0.01);
    double TR=heisenberg_neel_temperature_rpa(&hp,200);assert(TR<TN);return 1;
}
static int test_heis_frust(void) {
    assert(heisenberg_is_frustrated(HEISENBERG_LATTICE_TRIANGULAR)==1);
    assert(heisenberg_is_frustrated(HEISENBERG_LATTICE_SQUARE)==0);return 1;
}
static int test_heis_sg(void) {
    heisenberg_params_t h1=heisenberg_params_create(10,1.0,SPIN_HALF,HEISENBERG_LATTICE_CHAIN);
    assert(heisenberg_spin_gap(&h1,10)<0.2);
    heisenberg_params_t h2=heisenberg_params_create(10,1.0,SPIN_ONE,HEISENBERG_LATTICE_CHAIN);
    assert(heisenberg_spin_gap(&h2,10)>0.01);return 1;
}
static int test_dmft_bethe(void) {
    double complex G=dmft_bethe_greens_function(0.0+0.1*I,1.0);
    assert(cimag(G)<0.0);assert(fabs(creal(G))<0.01);return 1;
}
static int test_dmft_ht(void) {
    int n=50;double*e=malloc(n*sizeof(double));double*d=malloc(n*sizeof(double));
    for(int i=0;i<n;i++){e[i]=-1.0+2.0*i/(n-1);double x=e[i];d[i]=(fabs(x)<1.0)?(2.0/M_PI)*sqrt(1.0-x*x):0.0;}
    double complex z=0.0+0.1*I,Gz;
    dmft_hilbert_transform(e,d,n,&z,1,&Gz);
    double complex Ge=dmft_bethe_greens_function(z,1.0);
    assert(cabs(Gz-Ge)<0.1);free(e);free(d);return 1;
}
static int test_dmft_z(void) {
    dmft_self_energy_t S;S.n_omega=2;S.Sigma=malloc(2*sizeof(double complex));
    S.Sigma[0]=0.0-0.05*I;S.Sigma[1]=0.0-0.10*I;
    double Z=dmft_quasiparticle_weight(&S,100.0);
    assert(Z>0.2&&Z<0.6);free(S.Sigma);return 1;
}
static int test_dmft_d(void) {
    dmft_config_t c={4.0,2.0,50.0,1.0,20,0,10,1e-6,0.5,0};
    dmft_matsubara_gf_t G;G.n_omega=20;G.beta=50.0;
    G.iomega=malloc(20*sizeof(double));G.G=malloc(20*sizeof(double complex));
    dmft_self_energy_t S;S.n_omega=20;S.Sigma=malloc(20*sizeof(double complex));
    for(int n=0;n<20;n++){G.iomega[n]=(2.0*n+1.0)*M_PI/50.0;G.G[n]=1.0/(I*G.iomega[n]+2.0);S.Sigma[n]=2.0+0.0*I;}
    double D=dmft_double_occupancy(&c,&G,&S);assert(D>0.0&&D<1.0);
    free(G.iomega);free(G.G);free(S.Sigma);return 1;
}
static int test_corr_kl(void) {
    double Kw=correlation_luttinger_K_from_hubbard(0.1,1.0,0.5);assert(fabs(Kw-1.0)<0.1);
    double Ks=correlation_luttinger_K_from_hubbard(10.0,1.0,1.0);assert(fabs(Ks-0.5)<0.01);return 1;
}
static int test_corr_de(void) {
    assert(fabs(correlation_luttinger_dos_exponent(1.0))<1e-10);
    assert(fabs(correlation_luttinger_dos_exponent(0.5)-0.125)<1e-10);return 1;
}
static int test_corr_tk(void) {
    double TK=correlation_kondo_temperature(4.0,0.5,1.0);assert(TK>0.0&&TK<1.0);return 1;
}
static int test_corr_rw(void) {
    double chi=M_PI*M_PI/3.0;double RW=correlation_wilson_ratio(chi,1.0);
    assert(fabs(RW-1.0)<0.01);return 1;
}
static int test_corr_nest(void) {
    int nk=100;double*ek=malloc(nk*sizeof(double));
    for(int i=0;i<nk;i++){double k=-M_PI+2.0*M_PI*i/nk;ek[i]=-2.0*cos(k);}
    double q=correlation_nesting_quality(ek,nk,M_PI);assert(q>0.9);free(ek);return 1;
}
static int test_corr_mfl(void) {
    double complex S;correlation_marginal_fl_self_energy(0.1,0.01,0.3,1.0,&S);
    assert(cimag(S)<0.0);assert(fabs(creal(S))<0.5);return 1;
}
static int test_corr_pb(void) {
    assert(fabs(correlation_planckian_bound(1.0,1.0)-1.0)<0.01);
    assert(fabs(correlation_planckian_bound(1.0,10.0)-0.1)<0.01);return 1;
}
static int test_lanczos(void) {
    hubbard_params_t p=hubbard_params_create(4,1.0,4.0,HUBBARD_LATTICE_1D_CHAIN,HUBBARD_BC_PERIODIC);
    p.n_electrons=4;p.mu=2.0;
    unsigned long dim=hubbard_basis_dimension(4,2,2);
    hubbard_basis_state_t*b=malloc(dim*sizeof(hubbard_basis_state_t));
    hubbard_generate_basis(4,2,2,b);
    double complex*gs=malloc(dim*sizeof(double complex));
    double E0=hubbard_lanczos_ground_state(&p,b,(int)dim,10,gs);
    double Eb=-2.0*p.n_sites*p.t_hop;assert(E0>1.5*Eb);
    double D=hubbard_double_occupancy(&p,gs,b,(int)dim);
    assert(D>=0.0&&D<=1.0);
    double sc=hubbard_spin_correlation_nn(&p,gs,b,(int)dim);
    assert(sc<0.0);
    hubbard_free_basis(b,(int)dim);free(b);free(gs);return 1;
}
static int test_workflow(void) {
    hubbard_params_t p=hubbard_params_create(4,1.0,8.0,HUBBARD_LATTICE_1D_CHAIN,HUBBARD_BC_PERIODIC);
    p.n_electrons=4;p.mu=p.U_int/2.0;
    unsigned long dim=hubbard_basis_dimension(4,2,2);
    hubbard_basis_state_t*b=malloc(dim*sizeof(hubbard_basis_state_t));
    hubbard_generate_basis(4,2,2,b);
    double complex*gs=malloc(dim*sizeof(double complex));
    hubbard_lanczos_ground_state(&p,b,(int)dim,10,gs);
    hubbard_observables_t obs=hubbard_compute_observables(&p,gs,b,(int)dim,10);
    hubbard_phase_t ph=hubbard_classify_phase(&p,&obs);
    assert(ph>=HUBBARD_PHASE_METALLIC&&ph<=HUBBARD_PHASE_CHARGE_ORDER);
    hubbard_free_basis(b,(int)dim);free(b);free(gs);return 1;
}

int main(void) {
    printf("\n=== mini-strong-correlation Test Suite ===\n\n");
    printf("[Hubbard]\n");
    TEST(hubbard_create);TEST(hubbard_disp_1d);TEST(hubbard_disp_2d);
    TEST(hubbard_bw_1d);TEST(hubbard_bw_2d);TEST(hubbard_dos);
    TEST(hubbard_dim);TEST(hubbard_basis);TEST(hubbard_site);
    TEST(hubbard_ph);TEST(hubbard_half);TEST(hubbard_sex);TEST(hubbard_gutz);
    printf("\n[Mott]\n");
    TEST(mott_ratio);TEST(br_uc);TEST(cgap);TEST(zsa);
    printf("\n[Heisenberg]\n");
    TEST(heis_par);TEST(heis_sv);TEST(heis_bs);TEST(heis_gs);
    TEST(heis_tn);TEST(heis_frust);TEST(heis_sg);
    printf("\n[DMFT]\n");
    TEST(dmft_bethe);TEST(dmft_ht);TEST(dmft_z);TEST(dmft_d);
    printf("\n[Correlation]\n");
    TEST(corr_kl);TEST(corr_de);TEST(corr_tk);TEST(corr_rw);
    TEST(corr_nest);TEST(corr_mfl);TEST(corr_pb);
    printf("\n[Integration]\n");
    TEST(lanczos);TEST(workflow);
    printf("\n=== %d/%d tests passed ===\n\n",tests_passed,tests_run);
    return (tests_passed==tests_run)?0:1;
}
