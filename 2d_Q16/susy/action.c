// -----------------------------------------------------------------
// Measure total action, as needed by the hybrid Monte Carlo algorithm
// When this routine is called the CG should already have been run,
// so that the vector **sol contains (M_adjoint*M+shift[n])^(-1) * src
#include "susy_includes.h"
// -----------------------------------------------------------------



// -----------------------------------------------------------------
// For the gauge action and force, compute at each site
//   sum_mu [U_mu(x) * Udag_mu(x) - Udag_mu(x - mu) * U_mu(x - mu)]
//           U_mu(x) phi(x + mu) - phi(x) * U_mu(x)
// Add plaquette determinant contribution if G is non-zero
// Use tempmat and tempmat2 as temporary storage
void compute_DmuBos() {
  register int i;
  register site *s;
  int mu, nu, j;
  complex tc;
  msg_tag *mtag0 = NULL, *mtag1 = NULL, *mtag2 = NULL;

  FORALLDIR(mu) {
    // Gather phi and varphi from above
    mtag0 = start_gather_site(F_OFFSET(phi), sizeof(matrix),
                              goffset[mu], EVENANDODD, gen_pt[0]);
    mtag1 = start_gather_site(F_OFFSET(varphi), sizeof(matrix),
                              goffset[mu], EVENANDODD, gen_pt[1]);

    FORALLSITES(i, s) {
      mult_na(&(s->link[mu]), &(s->link[mu]), &(tempmat[i]));
      mult_an(&(s->link[mu]), &(s->link[mu]), &(tempmat2[i]));
    }

    // Gather tempmat2 from below
    mtag2 = start_gather_field(tempmat2, sizeof(matrix),
                               goffset[mu] + 1, EVENANDODD, gen_pt[2]);

    wait_gather(mtag0);
    wait_gather(mtag1);
    FORALLSITES(i, s) {
      mult_nn(&(s->link[mu]), (matrix *)(gen_pt[0][i]), &(Dmuphi[mu][i]));
      mult_nn_dif(&(s->phi), &(s->link[mu]), &(Dmuphi[mu][i]));

      mult_nn(&(s->link[mu]), (matrix *)(gen_pt[1][i]), &(Dmuvarphi[mu][i]));
      mult_nn_dif(&(s->varphi), &(s->link[mu]), &(Dmuvarphi[mu][i]));
    }
    cleanup_gather(mtag0);
    cleanup_gather(mtag1);

    wait_gather(mtag2);
    if (mu == 0) {
      FORALLSITES(i, s)        // Initialize
        sub_matrix(&(tempmat[i]), (matrix *)(gen_pt[2][i]), &(DmuUmu[i]));
    }
    else {
      FORALLSITES(i, s) {
        sum_matrix(&(tempmat[i]), &(DmuUmu[i]));
        dif_matrix((matrix *)(gen_pt[2][i]), &(DmuUmu[i]));
      }
    }
    cleanup_gather(mtag2);
  }

  // Add plaquette determinant contribution if G is non-zero
  // Assume compute_plaqdet() has already been run
  if (doG) {
    FORALLSITES(i, s) {
      FORALLDIR(mu) {
        FORALLDIR(nu) {
          if (mu == nu)
            continue;

          CADD(plaqdet[mu][nu][i], minus1, tc);
          CMULREAL(tc, G, tc);
          for (j = 0; j < NCOL; j++)
            CSUM(DmuUmu[i].e[j][j], tc);
        }
      }
    }
  }
}
// -----------------------------------------------------------------



// -----------------------------------------------------------------
// For the gauge action and force, compute at each site
//   U_mu(x) * U_nu(x + mu) - U_nu(x) * U_mu(x + nu)
// Use tempmat and tempmat2 as temporary storage
void compute_Fmunu() {
  register int i;
  register site *s;
  int mu, nu, index;
  matrix *mat0, *mat1;
  msg_tag *mtag0 = NULL, *mtag1 = NULL;

  FORALLDIR(mu) {
    for (nu = mu + 1; nu < NUMLINK; nu++) {
      index = plaq_index[mu][nu];
      mtag0 = start_gather_site(F_OFFSET(link[nu]), sizeof(matrix),
                                goffset[mu], EVENANDODD, gen_pt[0]);
      mtag1 = start_gather_site(F_OFFSET(link[mu]), sizeof(matrix),
                                goffset[nu], EVENANDODD, gen_pt[1]);

      wait_gather(mtag0);
      wait_gather(mtag1);
      FORALLSITES(i, s) {
        mat0 = (matrix *)(gen_pt[0][i]);
        mat1 = (matrix *)(gen_pt[1][i]);
        mult_nn(&(s->link[mu]), mat0, &(Fmunu[index][i]));
        mult_nn_dif(&(s->link[nu]), mat1, &(Fmunu[index][i]));
      }
      cleanup_gather(mtag0);
      cleanup_gather(mtag1);
    }
  }
}
// -----------------------------------------------------------------



// -----------------------------------------------------------------
// Compute [varphi, phi], [phibar, phi] and [varphibar, varphi]
void compute_commutators() {
  register int i;
  register site *s;

  FORALLSITES(i, s) {
    mult_nn(&(s->varphi),&(s->phi), &(vp_comm[i]));
    mult_nn_dif(&(s->phi), &(s->varphi), &(vp_comm[i]));

    mult_an(&(s->phi), &(s->phi), &(phi_comm[i]));
    mult_na_dif(&(s->phi), &(s->phi), &(phi_comm[i]));

    mult_an(&(s->varphi), &(s->varphi), &(varphi_comm[i]));
    mult_na_dif(&(s->varphi), &(s->varphi), &(varphi_comm[i]));
  }
}
// -----------------------------------------------------------------



// -----------------------------------------------------------------
// Standard gauge contribution to the action
// Include tunable coefficient C2 in the d^2 term
double gauge_action(int do_det) {
  register int i;
  register site *s;
  int index;
  double g_action = 0.0, norm = 0.5 * C2;
  complex tc;
  matrix tmat, tmat2;

  FORALLSITES(i, s) {
    // d^2 term normalized by C2 / 2
    // DmuUmu includes the plaquette determinant contribution if G is non-zero
    mult_nn(&(DmuUmu[i]), &(DmuUmu[i]), &tmat);
    scalar_mult_matrix(&tmat, norm, &tmat);

    // F^2 term
    for (index = 0; index < NPLAQ; index++) {
      mult_an(&(Fmunu[index][i]), &(Fmunu[index][i]), &tmat2);
      scalar_mult_sum_matrix(&tmat2, 2.0, &tmat); //2
    }

    if (do_det == 1) {
      det_project(&tmat, &tmat2);
      tc = trace(&tmat2);
    }
    else
      tc = trace(&tmat);

    g_action += tc.real;
#ifdef DEBUG_CHECK
    if (fabs(tc.imag) > IMAG_TOL)
      printf("node%d WARNING: Im[s_G[%d]] = %.4g\n", this_node, i, tc.imag);
#endif
  }
  g_action *= kappa;      // kappa = N/4*lambda
  g_doublesum(&g_action); // Sum a double over all nodes of mpi
  return g_action;
}
// -----------------------------------------------------------------



// -----------------------------------------------------------------
// Scalar action --- assume all commutators have been updated
double scalar_action(int do_det) {
  register int i, mu;
  register site *s;
  double s_act = 0.0;
  complex tc;
  matrix tmat, tmat2;

  FORALLSITES(i, s) {
    // 1/2 [phibar,phi]^2 term
    scalar_mult_nn(&(phi_comm[i]), &(phi_comm[i]), 0.5, &tmat);

    // 1/2[varphibar, varphi]^2 term
    scalar_mult_nn_sum(&(varphi_comm[i]), &(varphi_comm[i]), 0.5, &tmat);

    // DmuUmu * [phibar, phi] term
    mult_nn_sum(&(DmuUmu[i]),&(phi_comm[i]), &tmat);

    // DmuUmu * [varphibar, varphi] term
    mult_nn_sum(&(DmuUmu[i]), &(varphi_comm[i]), &tmat);

    // -2|Dmuphi|^2 term
    for (mu = 0; mu < NUMLINK; mu++) {
      scalar_mult_an_sum(&(Dmuphi[mu][i]), &(Dmuphi[mu][i]), 2.0, &tmat);
      scalar_mult_an_sum(&(Dmuvarphi[mu][i]), &(Dmuvarphi[mu][i]), 2.0, &tmat);
    }

    // [phibar, phi] * [varphibar, varphi] term
    mult_nn_sum(&(phi_comm[i]), &(varphi_comm[i]), &tmat);

    // -2|[varphi,phi]|^2 term
    scalar_mult_an_sum(&(vp_comm[i]), &(vp_comm[i]), 2.0, &tmat);

    if (do_det == 1) {
      det_project(&tmat, &tmat2);
      tc = trace(&tmat2);
    }
    else
      tc = trace(&tmat);
    s_act += tc.real;

#ifdef DEBUG_CHECK
    if (fabs(tc.imag) > IMAG_TOL)
      printf("node%d WARNING: Im[s_S[%d]] = %.4g\n", this_node, i, tc.imag);
#endif
  }
  s_act *= kappa;
  g_doublesum(&s_act);
  return s_act;
}
// -----------------------------------------------------------------



// -----------------------------------------------------------------
// Scalar potential contribution to the action
// Note factor of kappa
double bmass_action() {
  register int i, a;
  register site *s;
  double sum = 0.0;
#ifdef EIG_POT
  matrix tmat;
#else
  Real tr;
#endif

  FORALLSITES(i, s) {
    FORALLDIR(a) {
#ifdef EIG_POT
      mult_na(&(s->link[a]), &(s->link[a]), &tmat);
      scalar_add_diag(&tmat, -1.0);
      sum += realtrace(&tmat, &tmat);
    }

    mult_na(&(s->phi), &(s->phi), &tmat);
    scalar_add_diag(&tmat, -1.0);
    sum += realtrace(&tmat, &tmat);

    mult_na(&(s->varphi), &(s->varphi), &tmat);
    scalar_add_diag(&tmat, -1.0);
    sum += realtrace(&tmat, &tmat);
#else
      tr = one_ov_N * realtrace(&(s->link[a]), &(s->link[a])) - 1.0;
      sum += tr * tr;
    }

    tr = one_ov_N * realtrace(&(s->phi), &(s->phi)) - 1.0;
    sum += tr * tr;
    tr = one_ov_N * realtrace(&(s->varphi), &(s->varphi)) - 1.0;
    sum += tr * tr;
#endif
  }
  sum *= kappa * bmass * bmass;
  g_doublesum(&sum);
  return sum;
}
// -----------------------------------------------------------------



// -----------------------------------------------------------------
// Plaquette determinant contribution to the action
// Assume compute_plaqdet() has already been run
double det_action() {
  register int i;
  register site *s;
  int a, b;
  double re, im, det_action = 0.0;

  FORALLSITES(i, s) {
    FORALLDIR(a) {
      for (b = a + 1; b < NUMLINK; b++) {
        re = plaqdet[a][b][i].real;
        im = plaqdet[a][b][i].imag;
        det_action += (re - 1.0) * (re - 1.0);
        det_action += im * im;
      }
    }
  }
  det_action *= kappa_u1;
  g_doublesum(&det_action);
  return det_action;
}
// -----------------------------------------------------------------



// -----------------------------------------------------------------
// Fermion contribution to the action
// Include the ampdeg term to allow sanity check that the fermion action
// is 16 DIMF volume on average
// Since the pseudofermion src is fixed throughout the trajectory,
// ampdeg actually has no effect on Delta S (checked)
// sol, however, depends on the gauge fields through the CG
double fermion_action(Twist_Fermion *src, Twist_Fermion **sol) {
  register int i, j;
  register site *s;
  double sum = 0.0;
  complex ctmp;
#ifdef DEBUG_CHECK
  double im = 0.0;
#endif

  FORALLSITES(i, s) {
    sum += ampdeg4 * (double)magsq_TF(&(src[i]));
    for (j = 0; j < Norder; j++) {
      ctmp = TF_dot(&(src[i]), &(sol[j][i]));   // src^dag.sol[j]
      sum += (double)(amp4[j] * ctmp.real);
#ifdef DEBUG_CHECK  // Make sure imaginary part vanishes
      im += (double)(amp4[j] * ctmp.imag);
#endif
    }
  }
  g_doublesum(&sum);
#ifdef DEBUG_CHECK  // Make sure imaginary part vanishes
  g_doublesum(&im);
  node0_printf("S_f = (%.4g, %.4g)\n", sum, im);
#endif
  return sum;
}
// -----------------------------------------------------------------



// -----------------------------------------------------------------
// Bosonic momenta contribution to the action
double mom_action() {
  register int i, mu;
  register site *s;
  double sum = 0.0;

  FORALLSITES(i, s) {
    FORALLDIR(mu)
      sum += (double)realtrace(&(s->mom[mu]), &(s->mom[mu]));

    sum += (double)realtrace(&(s->mom_phi), &(s->mom_phi));
    sum += (double)realtrace(&(s->mom_varphi), &(s->mom_varphi));
  }
  g_doublesum(&sum);
  return sum;
}
// -----------------------------------------------------------------



// -----------------------------------------------------------------
// Print out zeros for pieces of the action that aren't included
double action(Twist_Fermion **src, Twist_Fermion ***sol) {
  double g_act, s_act, bmass_act = 0.0, p_act, f_act, det_act = 0.0;
  double total;

  g_act = gauge_action(NODET);
  s_act = scalar_action(NODET);

  if (bmass > IMAG_TOL)
    bmass_act = bmass_action();
  if (kappa_u1 > IMAG_TOL)
    det_act = det_action();

  node0_printf("action: ");
  node0_printf("gauge %.8g scalar %.8g bmass %.8g ", g_act, s_act, bmass_act);
  node0_printf("det %.8g ", det_act);

  total = g_act + bmass_act + det_act + s_act;
#ifndef PUREGAUGE
  int n;
  for (n = 0; n < Nroot; n++) {
    f_act = fermion_action(src[n], sol[n]);
    node0_printf("fermion%d %.8g ", n, f_act);
    total += f_act;
  }
#endif
  p_act = mom_action();
  node0_printf("mom %.8g ", p_act);
  total += p_act;
  node0_printf("sum %.8g\n", total);
  return total;
}
// -----------------------------------------------------------------
