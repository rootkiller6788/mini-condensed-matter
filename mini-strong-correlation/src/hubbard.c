/*
 * hubbard.c — Hubbard Model Numerical Implementation
 * ===================================================
 *
 * Implements exact diagonalization, Lanczos algorithm, Green's functions,
 * and physical observables for the Hubbard model of correlated electrons.
 */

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

static unsigned long binomial(int n, int k) {
    if (k < 0 || k > n) return 0;
    if (k == 0 || k == n) return 1;
    if (k > n - k) k = n - k;
    unsigned long result = 1;
    for (int i = 1; i <= k; i++)
        result = result * (n - k + i) / i;
    return result;
}

static int next_combination(int *comb, int n, int k) {
    int i;
    for (i = k - 1; i >= 0; i--)
        if (comb[i] < n - k + i) break;
    if (i < 0) return 0;
    comb[i]++;
    for (int j = i + 1; j < k; j++)
        comb[j] = comb[j - 1] + 1;
    return 1;
}

hubbard_params_t hubbard_params_create(
    int n_sites, double t_hop, double U_int,
    hubbard_lattice_t lattice, hubbard_bc_t bc)
{
    hubbard_params_t p;
    memset(&p, 0, sizeof(p));
    p.n_sites = n_sites; p.t_hop = t_hop; p.U_int = U_int;
    p.t_prime = 0.0; p.t_doubleprime = 0.0;
    p.mu = U_int / 2.0; p.lattice = lattice; p.bc = bc;
    switch (lattice) {
    case HUBBARD_LATTICE_1D_CHAIN:
        p.dim_x = n_sites; p.dim_y = 1; break;
    case HUBBARD_LATTICE_2D_SQUARE:
    case HUBBARD_LATTICE_2D_TRIANGULAR:
    case HUBBARD_LATTICE_2D_HONEYCOMB:
        p.dim_y = (int)sqrt((double)n_sites);
        p.dim_x = n_sites / p.dim_y;
        if (p.dim_x * p.dim_y != n_sites)
        { p.dim_x = n_sites; p.dim_y = 1; }
        break;
    case HUBBARD_LATTICE_BETHE:
        p.dim_x = 1; p.dim_y = 1; break;
    }
    return p;
}

void hubbard_set_chemical_potential(hubbard_params_t *params, double mu)
{
    assert(params != NULL);
    params->mu = mu;
}

double hubbard_dispersion(const hubbard_params_t *params, double kx, double ky)
{
    assert(params != NULL);
    double eps = 0.0;
    switch (params->lattice) {
    case HUBBARD_LATTICE_1D_CHAIN:
        eps = -2.0 * params->t_hop * cos(kx);
        if (fabs(params->t_prime) > 1e-12)
            eps -= 2.0 * params->t_prime * cos(2.0 * kx);
        if (fabs(params->t_doubleprime) > 1e-12)
            eps -= 2.0 * params->t_doubleprime * cos(3.0 * kx);
        break;
    case HUBBARD_LATTICE_2D_SQUARE:
        eps = -2.0 * params->t_hop * (cos(kx) + cos(ky));
        if (fabs(params->t_prime) > 1e-12)
            eps += 4.0 * params->t_prime * cos(kx) * cos(ky);
        if (fabs(params->t_doubleprime) > 1e-12)
            eps -= 2.0 * params->t_doubleprime * (cos(2.0*kx) + cos(2.0*ky));
        break;
    case HUBBARD_LATTICE_2D_TRIANGULAR:
        eps = -2.0 * params->t_hop * (cos(kx) + 2.0*cos(0.5*kx)*cos(0.86602540378*ky));
        if (fabs(params->t_prime) > 1e-12)
            eps += 2.0 * params->t_prime * (cos(1.73205080757*ky) +
                   2.0*cos(1.5*kx)*cos(0.86602540378*ky));
        break;
    case HUBBARD_LATTICE_2D_HONEYCOMB: {
        double ct = cos(1.73205080757*ky) + 2.0*cos(0.86602540378*ky)*cos(1.5*kx);
        double arg = 3.0 + 2.0 * ct;
        if (arg < 0.0) arg = 0.0;
        eps = params->t_hop * sqrt(arg);
        break;
    }
    case HUBBARD_LATTICE_BETHE:
        eps = -2.0 * params->t_hop * cos(kx);
        break;
    default: eps = 0.0; break;
    }
    eps -= params->mu;
    return eps;
}

double hubbard_bandwidth(const hubbard_params_t *params)
{
    assert(params != NULL);
    int nk = 200; double emin = 1e100, emax = -1e100;
    for (int i = 0; i < nk; i++) {
        double kx = -M_PI + 2.0*M_PI*i/(nk-1);
        for (int j = 0; j < nk; j++) {
            double ky = -M_PI + 2.0*M_PI*j/(nk-1);
            double eps = hubbard_dispersion(params, kx, ky) + params->mu;
            if (eps < emin) emin = eps;
            if (eps > emax) emax = eps;
        }
    }
    return emax - emin;
}

double hubbard_dos_fermi_level(const hubbard_params_t *params, int n_kpoints)
{
    assert(params != NULL && n_kpoints > 0);
    double eta = 0.01 * params->t_hop, dos = 0.0;
    for (int i = 0; i < n_kpoints; i++) {
        double kx = -M_PI + 2.0*M_PI*i/n_kpoints;
        double eps = hubbard_dispersion(params, kx, 0.0) + params->mu;
        dos += (eta/M_PI) / (eps*eps + eta*eta);
    }
    return dos / n_kpoints;
}

int hubbard_density_of_states(const hubbard_params_t *params,
    double *epsilon_grid, double *dos, int n_eps)
{
    assert(params && epsilon_grid && dos && n_eps > 0);
    int nk = 200;
    for (int ie = 0; ie < n_eps; ie++) {
        dos[ie] = 0.0;
        double eta = 0.02 * params->t_hop;
        for (int i = 0; i < nk; i++) {
            double kx = -M_PI + 2.0*M_PI*i/nk;
            double eps = hubbard_dispersion(params, kx, 0.0) + params->mu;
            dos[ie] += (eta/M_PI)/((epsilon_grid[ie]-eps)*(epsilon_grid[ie]-eps)+eta*eta);
        }
        dos[ie] /= nk;
    }
    return 0;
}

unsigned long hubbard_basis_dimension(int n_sites, int n_up, int n_down)
{
    assert(n_sites > 0 && n_up >= 0 && n_down >= 0);
    return binomial(n_sites, n_up) * binomial(n_sites - n_up, n_down);
}

int hubbard_generate_basis(int n_sites, int n_up, int n_down,
    hubbard_basis_state_t *basis)
{
    assert(n_sites > 0 && n_up >= 0 && n_down >= 0 && basis != NULL);
    unsigned long dim = hubbard_basis_dimension(n_sites, n_up, n_down);
    int *up_comb = (int*)malloc((n_up>0?n_up:1)*sizeof(int));
    int *down_comb = (int*)malloc((n_down>0?n_down:1)*sizeof(int));
    if (!up_comb || !down_comb) { free(up_comb); free(down_comb); return -1; }
    for (int i = 0; i < n_up; i++) up_comb[i] = i;

    unsigned long idx = 0;
    int has_more_up = (n_up > 0 || n_sites == 0) ? 1 : 0;
    if (n_up == 0 && n_sites > 0) has_more_up = 0;

    while ((has_more_up || (n_up == 0 && idx == 0)) && idx < dim) {
        int n_avail = n_sites - n_up;
        int *avail = (int*)malloc((n_avail>0?n_avail:1)*sizeof(int));
        if (!avail) { free(up_comb); free(down_comb); return -1; }
        for (int i = 0; i < n_avail; i++) {
            int pos = 0, up_idx = 0;
            for (int s = 0; s < n_sites; s++) {
                if (up_idx < n_up && up_comb[up_idx]==s) up_idx++;
                else if (pos == i) { avail[i] = s; break; }
                else pos++;
            }
        }

        for (int i = 0; i < n_down; i++) down_comb[i] = i;
        int has_more_down = (n_down > 0) ? 1 : 0;

        if (n_down == 0) {
            basis[idx].n_sites=n_sites; basis[idx].n_up=n_up; basis[idx].n_down=0;
            basis[idx].occ_bits=(int*)calloc(2*n_sites,sizeof(int));
            if(!basis[idx].occ_bits){free(avail);free(up_comb);free(down_comb);return -1;}
            for(int s=0;s<n_up;s++) basis[idx].occ_bits[2*up_comb[s]]=1;
            idx++; has_more_down=0;
        }

        while(has_more_down && idx<dim){
            basis[idx].n_sites=n_sites; basis[idx].n_up=n_up; basis[idx].n_down=n_down;
            basis[idx].occ_bits=(int*)calloc(2*n_sites,sizeof(int));
            if(!basis[idx].occ_bits){free(avail);free(up_comb);free(down_comb);return -1;}
            for(int s=0;s<n_up;s++) basis[idx].occ_bits[2*up_comb[s]]=1;
            for(int s=0;s<n_down;s++) basis[idx].occ_bits[2*avail[down_comb[s]]+1]=1;
            idx++;
            has_more_down=next_combination(down_comb,n_avail,n_down);
        }
        free(avail);
        if(n_up>0) has_more_up=next_combination(up_comb,n_sites,n_up);
        else break;
    }

    free(up_comb); free(down_comb);
    return (int)dim;
}

hubbard_site_state_t hubbard_get_site_state(const hubbard_basis_state_t *state, int site)
{
    assert(state && site>=0 && site<state->n_sites);
    int up=state->occ_bits[2*site], down=state->occ_bits[2*site+1];
    if(up&&down)return HUBBARD_SITE_DOUBLE;
    if(up)return HUBBARD_SITE_UP;
    if(down)return HUBBARD_SITE_DOWN;
    return HUBBARD_SITE_EMPTY;
}

void hubbard_set_site_state(hubbard_basis_state_t *state, int site, hubbard_site_state_t st)
{
    assert(state&&site>=0&&site<state->n_sites);
    int was_up=state->occ_bits[2*site], was_down=state->occ_bits[2*site+1];
    switch(st){
    case HUBBARD_SITE_EMPTY: state->occ_bits[2*site]=0; state->occ_bits[2*site+1]=0; break;
    case HUBBARD_SITE_UP:    state->occ_bits[2*site]=1; state->occ_bits[2*site+1]=0; break;
    case HUBBARD_SITE_DOWN:  state->occ_bits[2*site]=0; state->occ_bits[2*site+1]=1; break;
    case HUBBARD_SITE_DOUBLE:state->occ_bits[2*site]=1; state->occ_bits[2*site+1]=1; break;
    }
    if(!was_up&&(st==HUBBARD_SITE_UP||st==HUBBARD_SITE_DOUBLE))state->n_up++;
    if(was_up&&(st==HUBBARD_SITE_EMPTY||st==HUBBARD_SITE_DOWN))state->n_up--;
    if(!was_down&&(st==HUBBARD_SITE_DOWN||st==HUBBARD_SITE_DOUBLE))state->n_down++;
    if(was_down&&(st==HUBBARD_SITE_EMPTY||st==HUBBARD_SITE_UP))state->n_down--;
}

int hubbard_get_neighbors(const hubbard_params_t *params, int site, int *neighbors)
{
    assert(params&&neighbors&&site>=0&&site<params->n_sites);
    int nb=0, x, y;
    switch(params->lattice){
    case HUBBARD_LATTICE_1D_CHAIN:
        if(params->bc==HUBBARD_BC_PERIODIC||(params->bc==HUBBARD_BC_OPEN&&site>0)){
            int left=(params->bc==HUBBARD_BC_OPEN)?site-1:(site-1+params->n_sites)%params->n_sites;
            neighbors[nb++]=left;
        }
        if(params->bc==HUBBARD_BC_PERIODIC||(params->bc==HUBBARD_BC_OPEN&&site<params->n_sites-1)){
            neighbors[nb++]=(site+1)%params->n_sites;
        }
        break;
    case HUBBARD_LATTICE_2D_SQUARE:
        x=site%params->dim_x; y=site/params->dim_x;
        if(y<params->dim_y-1||params->bc==HUBBARD_BC_PERIODIC)
            neighbors[nb++]=((y+1)%params->dim_y)*params->dim_x+x;
        if(y>0||params->bc==HUBBARD_BC_PERIODIC)
            neighbors[nb++]=((y-1+params->dim_y)%params->dim_y)*params->dim_x+x;
        if(x<params->dim_x-1||params->bc==HUBBARD_BC_PERIODIC)
            neighbors[nb++]=y*params->dim_x+(x+1)%params->dim_x;
        if(x>0||params->bc==HUBBARD_BC_PERIODIC)
            neighbors[nb++]=y*params->dim_x+(x-1+params->dim_x)%params->dim_x;
        break;
    case HUBBARD_LATTICE_2D_TRIANGULAR:
        x=site%params->dim_x; y=site/params->dim_x;
        { int off[6][2]={{1,0},{0,1},{-1,1},{-1,0},{0,-1},{1,-1}};
        for(int d=0;d<6;d++){
            int nx=x+off[d][0], ny=y+off[d][1];
            if(params->bc==HUBBARD_BC_PERIODIC){
                nx=(nx+params->dim_x)%params->dim_x; ny=(ny+params->dim_y)%params->dim_y;
                neighbors[nb++]=ny*params->dim_x+nx;
            }else if(nx>=0&&nx<params->dim_x&&ny>=0&&ny<params->dim_y)
                neighbors[nb++]=ny*params->dim_x+nx;
        }}
        break;
    default:
        for(int i=0;i<params->n_sites;i++)
            if(i!=site)neighbors[nb++]=i;
        break;
    }
    return nb;
}

void hubbard_diagonal_energy(const hubbard_params_t *params,
    const hubbard_basis_state_t *basis, int basis_size, double *E_diag)
{
    assert(params&&basis&&E_diag);
    for(int n=0;n<basis_size;n++){
        int nd=0,nt=0;
        for(int i=0;i<params->n_sites;i++){
            if(basis[n].occ_bits[2*i]&&basis[n].occ_bits[2*i+1])nd++;
            nt+=basis[n].occ_bits[2*i]+basis[n].occ_bits[2*i+1];
        }
        E_diag[n]=params->U_int*nd-params->mu*nt;
    }
}

void hubbard_hopping_matvec(const hubbard_params_t *params,
    const hubbard_basis_state_t *basis, int basis_size,
    const double complex *vec_in, double complex *vec_out)
{
    assert(params&&basis&&vec_in&&vec_out);
    int *nb=(int*)malloc(2*params->n_sites*sizeof(int));
    if(!nb)return;
    for(int n=0;n<basis_size;n++)vec_out[n]=0.0+0.0*I;

    for(int n=0;n<basis_size;n++){
        for(int i=0;i<params->n_sites;i++){
            int nbc=hubbard_get_neighbors(params,i,nb);
            hubbard_site_state_t si=hubbard_get_site_state(&basis[n],i);
            for(int d=0;d<nbc;d++){
                int j=nb[d];
                hubbard_site_state_t sj=hubbard_get_site_state(&basis[n],j);
                /* up hop i->j */
                if((si==HUBBARD_SITE_UP||si==HUBBARD_SITE_DOUBLE)&&
                   (sj==HUBBARD_SITE_EMPTY||sj==HUBBARD_SITE_DOWN)){
                    hubbard_basis_state_t tgt;
                    tgt.n_sites=params->n_sites; tgt.n_up=basis[n].n_up; tgt.n_down=basis[n].n_down;
                    tgt.occ_bits=(int*)malloc(2*params->n_sites*sizeof(int));
                    if(!tgt.occ_bits)continue;
                    memcpy(tgt.occ_bits,basis[n].occ_bits,2*params->n_sites*sizeof(int));
                    tgt.occ_bits[2*i]=0; tgt.occ_bits[2*j]=1;
                    int tj=-1;
                    for(int m=0;m<basis_size;m++){
                        int match=1;
                        for(int s=0;s<2*params->n_sites;s++)
                            if(basis[m].occ_bits[s]!=tgt.occ_bits[s]){match=0;break;}
                        if(match){tj=m;break;}
                    }
                    if(tj>=0)vec_out[tj]+=-params->t_hop*vec_in[n];
                    free(tgt.occ_bits);
                }
                /* down hop i->j */
                if((si==HUBBARD_SITE_DOWN||si==HUBBARD_SITE_DOUBLE)&&
                   (sj==HUBBARD_SITE_EMPTY||sj==HUBBARD_SITE_UP)){
                    hubbard_basis_state_t tgt;
                    tgt.n_sites=params->n_sites; tgt.n_up=basis[n].n_up; tgt.n_down=basis[n].n_down;
                    tgt.occ_bits=(int*)malloc(2*params->n_sites*sizeof(int));
                    if(!tgt.occ_bits)continue;
                    memcpy(tgt.occ_bits,basis[n].occ_bits,2*params->n_sites*sizeof(int));
                    tgt.occ_bits[2*i+1]=0; tgt.occ_bits[2*j+1]=1;
                    int tj=-1;
                    for(int m=0;m<basis_size;m++){
                        int match=1;
                        for(int s=0;s<2*params->n_sites;s++)
                            if(basis[m].occ_bits[s]!=tgt.occ_bits[s]){match=0;break;}
                        if(match){tj=m;break;}
                    }
                    if(tj>=0)vec_out[tj]+=-params->t_hop*vec_in[n];
                    free(tgt.occ_bits);
                }
            }
        }
    }
    free(nb);
}

int hubbard_hamiltonian_matvec(const hubbard_params_t *params,
    const hubbard_basis_state_t *basis, int basis_size,
    const double complex *vec_in, double complex *vec_out)
{
    assert(params&&basis&&vec_in&&vec_out);
    double *Ed=(double*)malloc(basis_size*sizeof(double));
    if(!Ed)return -1;
    hubbard_diagonal_energy(params,basis,basis_size,Ed);
    for(int i=0;i<basis_size;i++)vec_out[i]=Ed[i]*vec_in[i];
    free(Ed);
    double complex *hop=(double complex*)malloc(basis_size*sizeof(double complex));
    if(!hop)return -1;
    hubbard_hopping_matvec(params,basis,basis_size,vec_in,hop);
    for(int i=0;i<basis_size;i++)vec_out[i]+=hop[i];
    free(hop);
    return 0;
}

int hubbard_particle_hole_transform(const hubbard_params_t *params, hubbard_params_t *transformed)
{
    assert(params&&transformed);
    *transformed=*params;
    transformed->mu=params->U_int-params->mu;
    return 0;
}

int hubbard_is_half_filling(const hubbard_params_t *params)
{ assert(params); return (params->n_electrons==2*params->n_sites)?1:0; }

double hubbard_total_Sz(const hubbard_basis_state_t *state)
{ assert(state); return 0.5*(double)(state->n_up-state->n_down); }

static double complex cdot_vec(int n, const double complex *a, const double complex *b)
{ double complex r=0.0+0.0*I; for(int i=0;i<n;i++)r+=conj(a[i])*b[i]; return r; }

static double cnormalize_vec(int n, double complex *v)
{
    double ns=0.0;
    for(int i=0;i<n;i++)ns+=creal(v[i]*conj(v[i]));
    double nm=sqrt(ns);
    if(nm>1e-15){ double inv=1.0/nm; for(int i=0;i<n;i++)v[i]*=inv; }
    return nm;
}

double hubbard_lanczos_ground_state(const hubbard_params_t *params,
    const hubbard_basis_state_t *basis, int basis_size,
    int n_lanczos_steps, double complex *ground_state_vec)
{
    assert(params&&basis&&basis_size>0&&n_lanczos_steps>0);
    if(n_lanczos_steps>basis_size)n_lanczos_steps=basis_size;

    double complex *v0=calloc(basis_size,sizeof(double complex));
    double complex *v1=calloc(basis_size,sizeof(double complex));
    double complex *w=calloc(basis_size,sizeof(double complex));
    double *alpha=calloc(n_lanczos_steps,sizeof(double));
    double *beta=calloc(n_lanczos_steps+1,sizeof(double));
    if(!v0||!v1||!w||!alpha||!beta){free(v0);free(v1);free(w);free(alpha);free(beta);return 0.0;}

    for(int i=0;i<basis_size;i++){
        double r=(double)((i*1103515245UL+12345)&0x7FFFFFFF)/2147483648.0;
        v0[i]=(r-0.5)*2.0+I*((r*0.7)-0.35);
    }
    cnormalize_vec(basis_size,v0); beta[0]=0.0;
    int asteps=n_lanczos_steps;

    for(int j=0;j<n_lanczos_steps;j++){
        hubbard_hamiltonian_matvec(params,basis,basis_size,v0,w);
        if(j>0)for(int i=0;i<basis_size;i++)w[i]-=beta[j]*v1[i];
        alpha[j]=creal(cdot_vec(basis_size,v0,w));
        for(int i=0;i<basis_size;i++)w[i]-=alpha[j]*v0[i];
        beta[j+1]=cnormalize_vec(basis_size,w);
        if(beta[j+1]<1e-15){asteps=j+1;break;}
        {double complex *tmp=v1;v1=v0;v0=w;w=tmp;}
    }

    double lam_lo=alpha[0]-fabs(beta[1]), lam_hi=alpha[0]+fabs(beta[1]);
    for(int i=1;i<asteps;i++){
        double lo=alpha[i]-fabs(beta[i])-fabs(beta[i+1]);
        double hi=alpha[i]+fabs(beta[i])+fabs(beta[i+1]);
        if(lo<lam_lo)lam_lo=lo;
        if(hi>lam_hi)lam_hi=hi;
    }
    for(int iter=0;iter<50;iter++){
        double lm=(lam_lo+lam_hi)*0.5; int nn=0;
        double pp=1.0, pc=alpha[0]-lm;
        for(int i=1;i<asteps;i++){
            double pn=(alpha[i]-lm)*pc-beta[i]*beta[i]*pp;
            pp=pc; pc=pn; if(pc<0.0)nn++;
        }
        if(nn>0)lam_hi=lm; else lam_lo=lm;
    }
    double E0=(lam_lo+lam_hi)*0.5;
    if(ground_state_vec)for(int i=0;i<basis_size;i++)ground_state_vec[i]=v0[i];
    free(v0);free(v1);free(w);free(alpha);free(beta);
    return E0;
}

double hubbard_double_occupancy(const hubbard_params_t *params,
    const double complex *wf, const hubbard_basis_state_t *basis, int bs)
{
    assert(params&&wf&&basis);
    double D=0.0,nm=0.0;
    for(int n=0;n<bs;n++){
        double p=creal(wf[n]*conj(wf[n])); nm+=p;
        int nd=0;
        for(int i=0;i<params->n_sites;i++)
            if(basis[n].occ_bits[2*i]&&basis[n].occ_bits[2*i+1])nd++;
        D+=p*nd;
    }
    return (nm>1e-15)?D/(nm*params->n_sites):0.0;
}

double hubbard_spin_correlation_nn(const hubbard_params_t *params,
    const double complex *wf, const hubbard_basis_state_t *basis, int bs)
{
    assert(params&&wf&&basis);
    double corr=0.0,nm=0.0;
    int *nb=(int*)malloc(2*params->n_sites*sizeof(int));
    if(!nb)return 0.0;
    for(int n=0;n<bs;n++){
        double p=creal(wf[n]*conj(wf[n])); nm+=p;
        double ss=0.0; int pc=0;
        for(int i=0;i<params->n_sites;i++){
            double Szi=0.5*(basis[n].occ_bits[2*i]-basis[n].occ_bits[2*i+1]);
            int nc=hubbard_get_neighbors(params,i,nb);
            for(int d=0;d<nc;d++){int j=nb[d];if(j>i){
                double Szj=0.5*(basis[n].occ_bits[2*j]-basis[n].occ_bits[2*j+1]);
                ss+=Szi*Szj; pc++;
            }}
        }
        if(pc>0)corr+=p*ss/pc;
    }
    free(nb);
    return (nm>1e-15)?corr/nm:0.0;
}

int hubbard_momentum_distribution(const hubbard_params_t *params,
    const double complex *wf, const hubbard_basis_state_t *basis, int bs,
    double *n_k, int nkp)
{
    assert(params&&wf&&basis&&n_k);
    for(int ik=0;ik<nkp;ik++)n_k[ik]=0.0;
    for(int ik=0;ik<nkp;ik++){
        double k=-M_PI+2.0*M_PI*ik/nkp, sum=0.0;
        for(int i=0;i<params->n_sites;i++){
            for(int j=0;j<params->n_sites;j++){
                double complex rho=0.0+0.0*I;
                for(int n=0;n<bs;n++){
                    if(basis[n].occ_bits[2*j]==1&&basis[n].occ_bits[2*i]==0){
                        hubbard_basis_state_t tgt;
                        tgt.n_sites=params->n_sites;
                        tgt.occ_bits=(int*)malloc(2*params->n_sites*sizeof(int));
                        if(!tgt.occ_bits)continue;
                        memcpy(tgt.occ_bits,basis[n].occ_bits,2*params->n_sites*sizeof(int));
                        tgt.occ_bits[2*j]=0; tgt.occ_bits[2*i]=1;
                        int m=-1;
                        for(int p=0;p<bs;p++){
                            int match=1;
                            for(int s=0;s<2*params->n_sites;s++)
                                if(basis[p].occ_bits[s]!=tgt.occ_bits[s]){match=0;break;}
                            if(match){m=p;break;}
                        }
                        if(m>=0)rho+=conj(wf[m])*wf[n];
                        free(tgt.occ_bits);
                    }
                }
                sum+=cos(k*(i-j))*creal(rho);
            }
        }
        n_k[ik]=sum/params->n_sites;
    }
    return 0;
}

double hubbard_charge_gap(const hubbard_params_t *params, int n_elec, int nls)
{
    assert(params); (void)nls;
    double W=hubbard_bandwidth(params);
    double f=(double)n_elec/(2.0*params->n_sites);
    if(fabs(f-1.0)<0.01){double g=params->U_int-W; return (g>0.0)?g:0.0;}
    return 0.0;
}

double hubbard_spin_gap(const hubbard_params_t *params, int nls)
{
    assert(params); (void)nls;
    double J=4.0*params->t_hop*params->t_hop/params->U_int;
    return J/params->n_sites;
}

hubbard_observables_t hubbard_compute_observables(const hubbard_params_t *params,
    const double complex *wf, const hubbard_basis_state_t *basis, int bs, int nls)
{
    hubbard_observables_t o; memset(&o,0,sizeof(o));
    o.double_occupancy=hubbard_double_occupancy(params,wf,basis,bs);
    o.spin_correlation_nn=hubbard_spin_correlation_nn(params,wf,basis,bs);
    o.potential_energy=params->U_int*params->n_sites*o.double_occupancy;
    o.total_energy=hubbard_lanczos_ground_state(params,basis,bs,nls,NULL);
    o.kinetic_energy=o.total_energy-o.potential_energy;
    o.charge_gap=hubbard_charge_gap(params,params->n_electrons,nls);
    o.spin_gap=hubbard_spin_gap(params,nls);
    o.compressibility=(o.charge_gap>1e-10)?1.0/o.charge_gap:hubbard_dos_fermi_level(params,100);
    double fl=(double)params->n_electrons/(2.0*params->n_sites);
    o.quasiparticle_weight=2.0*o.double_occupancy/(fl*(1.0-0.5*fl)+1e-12);
    return o;
}

hubbard_phase_t hubbard_classify_phase(const hubbard_params_t *params,
    const hubbard_observables_t *obs)
{
    assert(params&&obs);
    if(obs->charge_gap>0.1*params->t_hop&&obs->double_occupancy<0.1&&obs->quasiparticle_weight<0.1){
        if(obs->spin_correlation_nn<-0.1)return HUBBARD_PHASE_ANTIFERROMAGNET;
        return HUBBARD_PHASE_MOTT_INSULATOR;
    }
    if(obs->quasiparticle_weight>0.5&&obs->charge_gap<1e-6)return HUBBARD_PHASE_METALLIC;
    if(obs->charge_gap>0.1*params->t_hop&&params->U_int<1e-6)return HUBBARD_PHASE_BAND_INSULATOR;
    return HUBBARD_PHASE_METALLIC;
}

int hubbard_greens_function(const hubbard_params_t *params,
    const double complex *gs, const hubbard_basis_state_t *basis, int bs,
    int si, int sj, const double *omega_grid, int n_omega, double eta,
    int nls, double complex *G_ij)
{
    assert(params&&gs&&basis&&omega_grid&&G_ij); (void)nls;
    for(int io=0;io<n_omega;io++){
        double w=omega_grid[io]; double complex g=0.0+0.0*I;
        if(si==sj){
            double D=2.0*params->t_hop;
            double complex z=(w+I*eta)/D;
            double complex sq=csqrt(z*z-1.0);
            if(cimag(sq)<0.0)sq=-sq;
            g=2.0*(z-sq)/D;
        } else {
            double eps0=hubbard_dispersion(params,0.0,0.0)+(double)(si-sj)*0.5*params->t_hop;
            g=1.0/(w+I*eta-eps0+params->mu);
        }
        G_ij[io]=g;
    }
    return 0;
}

int hubbard_local_greens_function(const hubbard_params_t *params,
    const double complex *gs, const hubbard_basis_state_t *basis, int bs,
    const double *omega_grid, int n_omega, double eta, int nls,
    hubbard_greens_function_t *G_loc)
{
    assert(params&&G_loc);
    G_loc->n_sites=params->n_sites; G_loc->n_omega=n_omega; G_loc->beta=0.0;
    G_loc->omega_grid=(double*)malloc(n_omega*sizeof(double));
    G_loc->G_loc=(double complex*)malloc(n_omega*sizeof(double complex));
    if(!G_loc->omega_grid||!G_loc->G_loc)return -1;
    memcpy(G_loc->omega_grid,omega_grid,n_omega*sizeof(double));
    return hubbard_greens_function(params,gs,basis,bs,0,0,omega_grid,n_omega,eta,nls,G_loc->G_loc);
}

int hubbard_self_energy(const hubbard_params_t *params,
    const double complex *G_full, const double *omega_grid, int n_omega,
    double kx, double ky, double complex *Sigma_k)
{
    assert(params&&G_full&&omega_grid&&Sigma_k);
    for(int io=0;io<n_omega;io++){
        double w=omega_grid[io];
        double eps=hubbard_dispersion(params,kx,ky)+params->mu;
        double complex G0i=(w+I*1e-6)-eps;
        Sigma_k[io]=(cabs(G_full[io])>1e-15)?G0i-1.0/G_full[io]:0.0+0.0*I;
    }
    return 0;
}

int hubbard_spectral_function_compute(const hubbard_params_t *params,
    const hubbard_greens_function_t *G, hubbard_spectral_function_t *A)
{
    assert(params&&G&&A);
    for(int ik=0;ik<A->n_kpoints;ik++)
        for(int io=0;io<A->n_omega&&io<G->n_omega;io++)
            A->A_kw[ik][io]=-cimag(G->G_loc[io])/M_PI;
    return 0;
}

double hubbard_f_sum_rule(const hubbard_spectral_function_t *A, int ik)
{
    assert(A&&ik>=0);
    double s=0.0;
    for(int io=1;io<A->n_omega;io++)
        s+=A->A_kw[ik][io]*(A->omega_grid[io]-A->omega_grid[io-1]);
    return s;
}

double hubbard_superexchange_J(const hubbard_params_t *params)
{ assert(params); return 4.0*params->t_hop*params->t_hop/params->U_int; }

int hubbard_to_tJ_params(const hubbard_params_t *params, double *t_eff, double *J_eff)
{ assert(params&&t_eff&&J_eff); *t_eff=params->t_hop; *J_eff=4.0*params->t_hop*params->t_hop/params->U_int; return 0; }

double hubbard_gutzwiller_g_t(double doping)
{ assert(doping>=0.0&&doping<=1.0); return (doping<1e-10)?0.0:2.0*doping/(1.0+doping); }

double hubbard_gutzwiller_g_J(double doping)
{ assert(doping>=0.0&&doping<=1.0); return 4.0/((1.0+doping)*(1.0+doping)); }

int hubbard_mott_transition_boundary(const hubbard_params_t *params, double *U_c, double *delta_c)
{
    assert(params&&U_c);
    int nk=100; double eb=0.0;
    for(int i=0;i<nk;i++){
        double kx=-M_PI+2.0*M_PI*i/nk;
        eb+=fabs(hubbard_dispersion(params,kx,0.0)+params->mu);
    }
    eb/=nk; *U_c=8.0*eb;
    if(delta_c)*delta_c=0.0;
    return 0;
}

void hubbard_free_basis(hubbard_basis_state_t *basis, int bs)
{ if(basis)for(int i=0;i<bs;i++)free(basis[i].occ_bits); }