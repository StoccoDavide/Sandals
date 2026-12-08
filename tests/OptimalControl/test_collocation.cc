/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Sandals project is distributed under the BSD 2-Clause License.                            *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include <set>

#include <gtest/gtest.h>

#include "Sandals/Collocation.hh"
#include "Sandals/RungeKutta/RadauIIA3.hh"
#include "Sandals/RungeKutta/RadauIIA5.hh"
#include "Sandals/RungeKutta/GaussLegendre4.hh"
#include "Sandals/RungeKutta/RK4.hh"

#include "OptimalControlProblems.hh"
#include "PendulumProblems.hh"

using namespace Sandals;
using namespace TestOCP;

using VectorX = Eigen::Vector<Real, Eigen::Dynamic>;
using MatrixX = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>;

// Central finite differences of a vector function (dynamic sizes).
template <typename Function>
MatrixX fd(Function && g, VectorX const & z, Real const delta = 1.0e-6)
{
  VectorX const g0{g(z)};
  MatrixX J(g0.size(), z.size());
  for (Integer j{0}; j < z.size(); ++j) {
    VectorX z_p(z), z_m(z);
    z_p(j) += delta;
    z_m(j) -= delta;
    J.col(j) = (g(z_p) - g(z_m)) / (2.0*delta);
  }
  return J;
}

Real rel_error(MatrixX const & a, MatrixX const & b) {return (a - b).norm() / std::max(Real(1.0), b.norm());}

// Check sizes, sparsity patterns, and first/second derivatives of the transcription at a random point.
template <Integer S, Integer N, Integer U, Integer M = 0, Integer NP = 0, typename Problem>
void check_transcription(std::shared_ptr<Problem> problem, Tableau<Real, S> const & tableau,
  Integer const intervals, Real const tol, bool const stage_path = false, bool const sparsity = false,
  bool const nodes = true)
{
  std::shared_ptr<OptimalControlProblem<Real, N, U, M, NP>> const ocp{problem};
  SCOPED_TRACE(ocp->name() + " with " + tableau.name + (stage_path ? " (stage path)" : "") +
    (nodes ? "" : " (not at the nodes)") + (sparsity ? " (sparse)" : ""));
  Collocation<Real, S, N, U, M, NP> nlp(ocp, tableau, intervals);
  if (sparsity) {nlp.enable_sparsity();}
  if (stage_path) {nlp.enable_stage_path(true, nodes);}
  if (!nodes) {EXPECT_TRUE(nlp.node_path_rows().empty());}

  Integer const nz{nlp.variables_number()}, nc{nlp.constraints_number()};
  EXPECT_EQ(nz, intervals*(N + N*S + U) + N + intervals*M + NP);
  EXPECT_EQ(nlp.p_index() + NP, nz);
  EXPECT_EQ(nc, intervals*(N*S + N) + ocp->boundary_conditions_number() +
    (intervals + 1)*(static_cast<Integer>(nlp.node_path_rows().size()) + ocp->state_constraints_number()) +
    (stage_path ? intervals*S*static_cast<Integer>(nlp.stage_path_rows().size()) : 0) + intervals*M);
  EXPECT_LE(static_cast<Integer>(nlp.node_path_rows().size()), ocp->path_constraints_number());

  // Jacobian pattern: in range and without duplicates
  std::set<std::pair<Integer, Integer>> jac_set;
  for (Integer e{0}; e < nlp.jacobian_nnz(); ++e) {
    Integer const r{nlp.jacobian_rows()[e]}, c{nlp.jacobian_cols()[e]};
    ASSERT_TRUE(r >= 0 && r < nc && c >= 0 && c < nz);
    EXPECT_TRUE(jac_set.emplace(r, c).second) << "duplicate Jacobian entry (" << r << ", " << c << ")";
  }

  // Hessian pattern: lower triangle, in range and without duplicates
  std::set<std::pair<Integer, Integer>> hess_set;
  for (Integer e{0}; e < nlp.hessian_nnz(); ++e) {
    Integer const r{nlp.hessian_rows()[e]}, c{nlp.hessian_cols()[e]};
    ASSERT_TRUE(r >= c && r < nz && c >= 0);
    EXPECT_TRUE(hess_set.emplace(r, c).second) << "duplicate Hessian entry (" << r << ", " << c << ")";
  }

  // Random evaluation point and multipliers
  std::srand(7);
  VectorX const z{VectorX::Random(nz)*0.5};
  VectorX const lambda{VectorX::Random(nc)};
  Real const sigma{0.7};

  // Gradient, Jacobian, and Hessian of the Lagrangian against finite differences
  VectorX const grad{nlp.objective_gradient(z)};
  EXPECT_LT(rel_error(grad.transpose(), fd([&] (VectorX const & w)
    {return VectorX::Constant(1, nlp.objective(w));}, z)), tol);

  MatrixX const J{nlp.jacobian_dense(z)};
  EXPECT_LT(rel_error(J, fd([&] (VectorX const & w) {return nlp.constraints(w);}, z)), tol);

  MatrixX const H{nlp.hessian_dense(z, sigma, lambda)};
  MatrixX const H_fd{fd([&] (VectorX const & w)
    {return VectorX(sigma*nlp.objective_gradient(w) + nlp.jacobian_dense(w).transpose()*lambda);}, z)};
  EXPECT_LT(rel_error(H, H_fd), tol);

  // Every nonzero of the dense derivatives must be in the sparsity patterns
  for (Integer r{0}; r < nc; ++r) {
    for (Integer c{0}; c < nz; ++c) {
      if (J(r, c) != 0.0) {EXPECT_TRUE(jac_set.count({r, c})) << "Jacobian entry out of pattern (" << r << ", " << c << ")";}
    }
  }
  for (Integer r{0}; r < nz; ++r) {
    for (Integer c{0}; c <= r; ++c) {
      if (std::abs(H_fd(r, c)) > 1.0e-6) {EXPECT_TRUE(hess_set.count({r, c})) << "Hessian entry out of pattern (" << r << ", " << c << ")";}
    }
  }
}

TEST(Collocation, VanDerPolDerivatives) {
  auto ocp = std::make_shared<VanDerPolOCP>(1.0);
  check_transcription<2, 2, 1>(ocp, RadauIIA3Tableau<Real>(), 4, 1.0e-6);
  check_transcription<3, 2, 1>(ocp, RadauIIA5Tableau<Real>(), 3, 1.0e-6);
  check_transcription<2, 2, 1>(ocp, GaussLegendre4Tableau<Real>(), 3, 1.0e-6);
  check_transcription<4, 2, 1>(ocp, RK4Tableau<Real>(), 3, 1.0e-6);
}

TEST(Collocation, StagePathConstraintsDerivatives) {
  // Path constraints also imposed at the stage points, with dense and with sparse blocks
  auto ocp = std::make_shared<VanDerPolOCP>(1.0);
  check_transcription<3, 2, 1>(ocp, RadauIIA5Tableau<Real>(), 3, 1.0e-6, true);
  check_transcription<2, 2, 1>(ocp, RadauIIA3Tableau<Real>(), 4, 1.0e-6, true);
  check_transcription<3, 2, 1>(ocp, RadauIIA5Tableau<Real>(), 3, 1.0e-6, true, true);
}

// Pendulum with invariants and a nonlinear path constraint (finite differences derivatives), to check
// the rows of the invariants after the stage path constraints
template <typename Base>
class PendulumWithPath : public Base
{
public:
  using Base::Base;
  using VectorF = typename Base::VectorF;
  using VectorU = typename Base::VectorU;
  Integer path_constraints_number() const override {return 1;}
  VectorX path_constraints(VectorF const & x, VectorU const & u, Real /*t*/) const override
  {return VectorX::Constant(1, x(0)*x(1) + x(2)*x(2) + u(0)*u(0));}
  VectorX path_constraints_lower() const override {return VectorX::Constant(1, -10.0);}
  VectorX path_constraints_upper() const override {return VectorX::Constant(1, 10.0);}
};

// Pendulum with a mixed constraint (at the stage points only) and a pure state constraint (at the
// nodes only), given by infinite bounds where they are not imposed
template <typename Base>
class PendulumWithMixedPath : public Base
{
public:
  using Base::Base;
  using VectorF = typename Base::VectorF;
  using VectorU = typename Base::VectorU;
  Integer path_constraints_number() const override {return 2;}
  VectorX path_constraints(VectorF const & x, VectorU const & u, Real /*t*/) const override
  {return VectorX{{x(0)*x(1) + u(0)*u(0), x(2)*x(2)}};}
  VectorX path_constraints_lower() const override {return VectorX{{-INFTY, -10.0}};}
  VectorX path_constraints_upper() const override {return VectorX{{INFTY, 10.0}};}
  VectorX stage_path_constraints_lower() const override {return VectorX{{-10.0, -INFTY}};}
  VectorX stage_path_constraints_upper() const override {return VectorX{{10.0, INFTY}};}
};

TEST(Collocation, MixedAndPurePathConstraints) {
  // Each row is imposed only where its bounds are not both infinite: the mixed one at the stage
  // points, the pure one at the nodes; the derivatives hold with the rows so selected
  using Problem = PendulumWithMixedPath<PendulumSwingUpOCP<PendulumIndex1<2>>>;
  check_transcription<3, 5, 1, 2>(std::make_shared<Problem>(2.0), RadauIIA5Tableau<Real>(), 3, 1.0e-5, true);
  check_transcription<3, 5, 1, 2>(std::make_shared<Problem>(2.0), RadauIIA5Tableau<Real>(), 3, 1.0e-5, true, true);
  auto const ocp{std::make_shared<Problem>(2.0)};
  RadauIIA5Tableau<Real> const tableau;
  Collocation<Real, 3, 5, 1, 2> nlp(ocp, tableau, 4);
  EXPECT_EQ(nlp.node_path_rows(), std::vector<Integer>{1});
  EXPECT_EQ(nlp.stage_path_number(), 0);
  nlp.enable_stage_path();
  EXPECT_EQ(nlp.stage_path_rows(), std::vector<Integer>{0});
  EXPECT_EQ(nlp.stage_path_number(), 4*3);
  std::srand(5);
  VectorX const z{VectorX::Random(nlp.variables_number())};
  VectorX const c{nlp.constraints(z)};
  VectorX z_l, z_u, c_l, c_u;
  nlp.bounds(z_l, z_u, c_l, c_u);
  Real const h{(ocp->t_end() - ocp->t_ini())/4.0};
  for (Integer k{0}; k < 4; ++k) {
    Eigen::Vector<Real, 5> const x_k{z.segment<5>(nlp.x_index(k))};
    Eigen::Vector<Real, 1> const u_k{z.segment<1>(nlp.u_index(k))};
    EXPECT_NEAR(c(nlp.path_row(k)), ocp->path_constraints(x_k, u_k, ocp->t_ini() + k*h)(1), 1.0e-14);
    EXPECT_EQ(c_u(nlp.path_row(k)), 10.0);
    for (Integer i{0}; i < 3; ++i) {
      Eigen::Vector<Real, 5> x_i{x_k};
      for (Integer j{0}; j < 3; ++j) {x_i += tableau.A(i, j)*z.segment<5>(nlp.K_index(k, j));}
      EXPECT_NEAR(c(nlp.stage_path_row(k, i)), ocp->path_constraints(x_i, u_k, ocp->t_ini() + (k + tableau.c(i))*h)(0), 1.0e-14);
      EXPECT_EQ(c_l(nlp.stage_path_row(k, i)), -10.0);
    }
  }
}

/*\
 |  Pure state constraints at the nodes
\*/

// Nonlinear pure state constraints on the first two states, with exact derivatives and a sparse
// structure (the defaults of the problem are checked against them separately)
template <typename Base>
class WithStateConstraints : public Base
{
public:
  using Base::Base;
  using typename Base::VectorF;
  using typename Base::MatrixF;
  using typename Base::MatrixXb;
  using Base::INFTY;
  static constexpr Integer N{VectorF::RowsAtCompileTime};

  Integer state_constraints_number() const override {return 2;}
  VectorX state_constraints(VectorF const & x, Real t) const override
  {return VectorX{{x(0)*x(1) + std::sin(t)*x(1)*x(1), x(0)*x(0)*x(0)}};}
  VectorX state_constraints_lower() const override {return VectorX{{-1.0, -INFTY}};}
  VectorX state_constraints_upper() const override {return VectorX{{1.0, 2.0}};}
  MatrixX state_constraints_jacobian(VectorF const & x, Real t) const override
  {
    MatrixX J(MatrixX::Zero(2, N));
    J(0, 0) = x(1); J(0, 1) = x(0) + 2.0*std::sin(t)*x(1);
    J(1, 0) = 3.0*x(0)*x(0);
    return J;
  }
  MatrixF state_constraints_hessian(VectorF const & x, Real t, VectorX const & l) const override
  {
    MatrixF H(MatrixF::Zero());
    H(0, 0) = 6.0*x(0)*l(1);
    H(0, 1) = H(1, 0) = l(0);
    H(1, 1) = 2.0*std::sin(t)*l(0);
    return H;
  }
  MatrixXb state_jacobian_pattern() const override
  {
    MatrixXb P(MatrixXb::Constant(2, N, false));
    P(0, 0) = P(0, 1) = P(1, 0) = true;
    return P;
  }
  MatrixXb state_hessian_pattern() const override
  {
    MatrixXb P(MatrixXb::Constant(N, N, false));
    P.topLeftCorner(2, 2).setConstant(true);
    return P;
  }
  // The same, with the derivatives and the patterns of the defaults
  MatrixX default_jacobian(VectorF const & x, Real t) const {return Base::state_constraints_jacobian(x, t);}
  MatrixF default_hessian(VectorF const & x, Real t, VectorX const & l) const {return Base::state_constraints_hessian(x, t, l);}
};

TEST(Collocation, StateConstraintsDerivatives) {
  // Pure state constraints at the nodes, with the path constraints at the nodes, at the stage points
  // as well, or at the stage points only; dense and sparse blocks
  auto const vdp{std::make_shared<WithStateConstraints<VanDerPolOCP>>(1.0)};
  for (bool const sparse : {false, true}) {
    check_transcription<3, 2, 1>(vdp, RadauIIA5Tableau<Real>(), 3, 1.0e-6, false, sparse);
    check_transcription<3, 2, 1>(vdp, RadauIIA5Tableau<Real>(), 3, 1.0e-6, true, sparse);
    check_transcription<3, 2, 1>(vdp, RadauIIA5Tableau<Real>(), 3, 1.0e-6, true, sparse, false);
    check_transcription<2, 2, 1>(vdp, GaussLegendre4Tableau<Real>(), 4, 1.0e-6, true, sparse, false);
  }
}

TEST(Collocation, StateConstraintsWithInvariants) {
  // Pendulum with invariants: the mixed constraint at the stage points only, the pure state
  // constraints at the nodes, and the invariants rows after them
  using Problem = WithStateConstraints<PendulumWithPath<PendulumSwingUpOCP<PendulumIndex1<2>>>>;
  for (bool const sparse : {false, true}) {
    check_transcription<3, 5, 1, 2>(std::make_shared<Problem>(2.0), RadauIIA5Tableau<Real>(), 3, 1.0e-5, false, sparse);
    check_transcription<3, 5, 1, 2>(std::make_shared<Problem>(2.0), RadauIIA5Tableau<Real>(), 3, 1.0e-5, true, sparse, false);
  }
}

TEST(Collocation, StateConstraintsDefaults) {
  // The finite differences defaults of the problem agree with the exact derivatives, and by default
  // a problem has no pure state constraints
  WithStateConstraints<VanDerPolOCP> const ocp(1.0);
  Eigen::Vector<Real, 2> const x(0.3, -0.7);
  VectorX const l{{1.3, -0.8}};
  EXPECT_LT(rel_error(ocp.default_jacobian(x, 0.4), ocp.state_constraints_jacobian(x, 0.4)), 1.0e-8);
  EXPECT_LT(rel_error(ocp.default_hessian(x, 0.4, l), ocp.state_constraints_hessian(x, 0.4, l)), 1.0e-4);
  VanDerPolOCP const none(1.0);
  EXPECT_EQ(none.state_constraints_number(), 0);
  EXPECT_EQ(none.state_jacobian_pattern().rows(), 0);
  EXPECT_EQ(none.state_constraints_lower().size(), 0);
}

TEST(Collocation, StateConstraintsLayout) {
  // Rows: dynamics, boundary, g at the nodes, q at the nodes, g at the stage points, invariants. The
  // stage path constraints can be kept off the nodes, and the default keeps them there.
  using Problem = WithStateConstraints<PendulumWithPath<PendulumSwingUpOCP<PendulumIndex1<2>>>>;
  auto const ocp{std::make_shared<Problem>(2.0)};
  RadauIIA5Tableau<Real> const tableau;
  Integer const n{4}, nq{2};
  Collocation<Real, 3, 5, 1, 2> nlp(ocp, tableau, n);
  EXPECT_EQ(nlp.state_constraints_number(), nq);
  EXPECT_EQ(nlp.node_path_number(), 1);
  EXPECT_EQ(nlp.state_row(0), nlp.path_row(n + 1));
  EXPECT_EQ(nlp.invariants_row(0), nlp.state_row(n + 1));
  nlp.enable_stage_path();
  EXPECT_EQ(nlp.node_path_number(), 1); // the default keeps the nodes
  nlp.enable_stage_path(true, false);
  EXPECT_EQ(nlp.node_path_number(), 0);
  EXPECT_EQ(nlp.stage_point_path_number(), 1);
  EXPECT_EQ(nlp.state_row(0), nlp.path_row(0));
  EXPECT_EQ(nlp.stage_path_row(0, 0), nlp.state_row(n + 1));
  EXPECT_EQ(nlp.invariants_row(0), nlp.stage_path_row(n - 1, 2) + 1);
  EXPECT_EQ(nlp.invariants_row(n - 1) + 2, nlp.constraints_number());
  nlp.enable_stage_path(false, false); // disabling the stage points restores the nodes
  EXPECT_EQ(nlp.node_path_number(), 1);
  nlp.enable_stage_path(true, false);

  std::srand(11);
  VectorX const z{VectorX::Random(nlp.variables_number())};
  VectorX const c{nlp.constraints(z)};
  VectorX z_l, z_u, c_l, c_u;
  nlp.bounds(z_l, z_u, c_l, c_u);
  Real const h{(ocp->t_end() - ocp->t_ini())/n};
  for (Integer k{0}; k <= n; ++k) {
    Eigen::Vector<Real, 5> const x_k{z.segment<5>(nlp.x_index(k))};
    VectorX const q{ocp->state_constraints(x_k, ocp->t_ini() + k*h)};
    for (Integer r{0}; r < nq; ++r) {
      EXPECT_NEAR(c(nlp.state_row(k) + r), q(r), 1.0e-14);
      EXPECT_EQ(c_l(nlp.state_row(k) + r), ocp->state_constraints_lower()(r));
      EXPECT_EQ(c_u(nlp.state_row(k) + r), ocp->state_constraints_upper()(r));
    }
  }
  for (Integer k{0}; k < n; ++k) {
    for (Integer i{0}; i < 3; ++i) {
      Eigen::Vector<Real, 5> x_i{z.segment<5>(nlp.x_index(k))};
      for (Integer j{0}; j < 3; ++j) {x_i += tableau.A(i, j)*z.segment<5>(nlp.K_index(k, j));}
      Eigen::Vector<Real, 1> const u_k{z.segment<1>(nlp.u_index(k))};
      EXPECT_NEAR(c(nlp.stage_path_row(k, i)), ocp->path_constraints(x_i, u_k, ocp->t_ini() + (k + tableau.c(i))*h)(0), 1.0e-14);
      EXPECT_EQ(c_u(nlp.stage_path_row(k, i)), 10.0);
    }
  }
}

TEST(Collocation, MultipliersLayout) {
  // Each multiplier of the continuous problem is read from its NLP row: the densities divided by the
  // quadrature weights, the masses and the other multipliers as they are
  using Problem = WithStateConstraints<PendulumWithMixedPath<PendulumSwingUpOCP<PendulumIndex1<2>>>>;
  auto const ocp{std::make_shared<Problem>(2.0)};
  RadauIIA5Tableau<Real> const tableau;
  Integer const n{4}, S{3};
  Collocation<Real, 3, 5, 1, 2> nlp(ocp, tableau, n);
  nlp.enable_stage_path();
  VectorX const lambda{VectorX::LinSpaced(nlp.constraints_number(), 1.0, Real(nlp.constraints_number()))};
  auto const at = [&lambda] (Integer const row) {return lambda(row);};
  auto const m{nlp.multipliers(lambda)};
  Real const h{(ocp->t_end() - ocp->t_ini())/n};
  ASSERT_EQ(m.dynamics.cols(), n*S);
  ASSERT_EQ(m.costate.cols(), n + 1);
  ASSERT_EQ(m.state.rows(), 2);
  ASSERT_EQ(m.path_nodes.rows(), 2);
  EXPECT_TRUE(m.costate.col(0).array().isNaN().all());
  for (Integer k{0}; k < n; ++k) {
    for (Integer i{0}; i < S; ++i) {
      Real const w{h*tableau.b(i)};
      for (Integer a{0}; a < 5; ++a) {EXPECT_NEAR(m.dynamics(a, k*S + i), at(nlp.stage_row(k, i) + a)/w, 1.0e-12);}
      EXPECT_NEAR(m.path_stages(0, k*S + i), at(nlp.stage_path_row(k, i))/w, 1.0e-12); // the mixed row
      EXPECT_EQ(m.path_stages(1, k*S + i), 0.0);                                         // not imposed there
    }
    for (Integer a{0}; a < 5; ++a) {EXPECT_EQ(m.costate(a, k + 1), at(nlp.continuity_row(k) + a));}
    for (Integer a{0}; a < 2; ++a) {EXPECT_EQ(m.invariants(a, k), at(nlp.invariants_row(k) + a));}
  }
  for (Integer k{0}; k <= n; ++k) {
    EXPECT_EQ(m.path_nodes(0, k), 0.0);
    EXPECT_EQ(m.path_nodes(1, k), at(nlp.path_row(k)));
    for (Integer r{0}; r < 2; ++r) {EXPECT_EQ(m.state(r, k), at(nlp.state_row(k) + r));}
  }

  // With the variables, the costate at t_0 from the transversality condition: the pendulum fixes
  // the initial states through the boundary conditions
  std::srand(13);
  VectorX const z{VectorX::Random(nlp.variables_number())};
  auto const m0{nlp.multipliers(z, lambda)};
  MatrixX const Jb{ocp->boundary_conditions_jacobian(nlp.x(z, 0), nlp.x(z, n))};
  VectorX const p_0{-ocp->mayer_gradient(nlp.x(z, 0), nlp.x(z, n)).head<5>() -
    Jb.leftCols(5).transpose()*lambda.segment(nlp.boundary_row(), ocp->boundary_conditions_number())};
  EXPECT_LT((m0.costate.col(0) - p_0).norm(), 1.0e-12);
  EXPECT_EQ(m0.costate.rightCols(n), m.costate.rightCols(n));
}

TEST(Collocation, StagePathConstraintsWithInvariants) {
  check_transcription<3, 5, 1, 2>(std::make_shared<PendulumWithPath<PendulumSwingUpOCP<PendulumIndex1<2>>>>(2.0),
    RadauIIA5Tableau<Real>(), 3, 1.0e-5, true);
  check_transcription<3, 5, 1, 2>(std::make_shared<PendulumWithPath<PendulumSwingUpOCP<PendulumIndex1<2>>>>(2.0),
    RadauIIA5Tableau<Real>(), 3, 1.0e-5, true, true);
}

TEST(Collocation, StagePathConstraintsValues) {
  // The stage path constraints are the path constraints at the stage values and the interval controls
  auto ocp = std::make_shared<VanDerPolOCP>(1.0);
  std::shared_ptr<OptimalControlProblem<Real, 2, 1>> const base{ocp};
  RadauIIA5Tableau<Real> const tableau;
  Collocation<Real, 3, 2, 1> nlp(base, tableau, 4);
  nlp.enable_stage_path();
  std::srand(3);
  VectorX const z{VectorX::Random(nlp.variables_number())};
  VectorX const c{nlp.constraints(z)};
  Real const h{(base->t_end() - base->t_ini())/4.0};
  for (Integer k{0}; k < 4; ++k) {
    for (Integer i{0}; i < 3; ++i) {
      Eigen::Vector<Real, 2> x_i{z.segment<2>(nlp.x_index(k))};
      for (Integer j{0}; j < 3; ++j) {x_i += tableau.A(i, j)*z.segment<2>(nlp.K_index(k, j));}
      VectorX const g{base->path_constraints(x_i, z.segment<1>(nlp.u_index(k)), base->t_ini() + (k + tableau.c(i))*h)};
      EXPECT_NEAR(c(nlp.stage_path_row(k, i)), g(0), 1.0e-14);
    }
  }
}

// Van der Pol with bounds on the path constraint that differ between the nodes and the stage points
class VanDerPolStageBounds : public VanDerPolOCP
{
public:
  using VanDerPolOCP::VanDerPolOCP;
  VectorX stage_path_constraints_lower() const override {return VectorX::Constant(1, -INFTY);}
  VectorX stage_path_constraints_upper() const override {return VectorX::Constant(1, INFTY);}
};

TEST(Collocation, StagePathBounds) {
  // By default the stage points take the bounds of the nodes; a problem can override them (here, the
  // path constraint is left free at the stage points, where it is then not imposed)
  RadauIIA5Tableau<Real> const tableau;
  auto const check = [&tableau] (std::shared_ptr<OptimalControlProblem<Real, 2, 1>> const & ocp, bool const free) {
    Collocation<Real, 3, 2, 1> nlp(ocp, tableau, 4);
    nlp.enable_stage_path();
    VectorX z_l, z_u, c_l, c_u;
    nlp.bounds(z_l, z_u, c_l, c_u);
    VectorX const g_l{ocp->path_constraints_lower()}, g_u{ocp->path_constraints_upper()};
    for (Integer k{0}; k <= 4; ++k) {
      EXPECT_EQ(c_l(nlp.path_row(k)), g_l(0));
      EXPECT_EQ(c_u(nlp.path_row(k)), g_u(0));
    }
    if (free) {EXPECT_EQ(nlp.stage_path_number(), 0); return;} // a free row is not imposed
    for (Integer k{0}; k < 4; ++k) {
      for (Integer i{0}; i < 3; ++i) {
        EXPECT_EQ(c_l(nlp.stage_path_row(k, i)), g_l(0));
        EXPECT_EQ(c_u(nlp.stage_path_row(k, i)), g_u(0));
      }
    }
  };
  check(std::make_shared<VanDerPolOCP>(1.0), false);
  check(std::make_shared<VanDerPolStageBounds>(1.0), true);
}

TEST(Collocation, VanDerPolFiniteDifferencesDefaults) {
  // All derivatives of the problem come from the finite differences defaults (looser tolerance)
  auto ocp = std::make_shared<VanDerPolOCPValuesOnly>(1.0);
  check_transcription<3, 2, 1>(ocp, RadauIIA5Tableau<Real>(), 3, 1.0e-4);
}

TEST(Collocation, DAEDerivatives) {
  auto ocp = std::make_shared<SemiLinearDAEOCP>();
  check_transcription<2, 2, 1>(ocp, RadauIIA3Tableau<Real>(), 4, 1.0e-6);
  check_transcription<3, 2, 1>(ocp, RadauIIA5Tableau<Real>(), 3, 1.0e-6);
}

TEST(Collocation, Index3DAEDerivatives) {
  // Cartesian pendulum (index-3 DAE) with exact Hessians, and the angle ODE with defaults
  check_transcription<3, 5, 1>(std::make_shared<PendulumIndex3OCP>(2.0, 6.0), RadauIIA5Tableau<Real>(), 3, 1.0e-6);
  check_transcription<2, 5, 1>(std::make_shared<PendulumIndex3OCP>(2.0), RadauIIA3Tableau<Real>(), 4, 1.0e-6);
  check_transcription<3, 2, 1>(std::make_shared<PendulumAngleOCP>(2.0), RadauIIA5Tableau<Real>(), 3, 1.0e-5);

  // The exact Hessians of the index-3 system agree with the finite differences defaults
  PendulumIndex3 p;
  std::srand(3);
  Eigen::Vector<Real, 5> const x{Eigen::Vector<Real, 5>::Random()}, xd{Eigen::Vector<Real, 5>::Random()};
  Eigen::Vector<Real, 5> const l{Eigen::Vector<Real, 5>::Random()};
  Eigen::Vector<Real, 1> const u(0.3);
  EXPECT_LT(rel_error(p.HF_x_x(x, xd, u, 0.0, l), p.Base::HF_x_x(x, xd, u, 0.0, l)), 1.0e-8);
  EXPECT_LT(rel_error(p.HF_x_x_dot(x, xd, u, 0.0, l), p.Base::HF_x_x_dot(x, xd, u, 0.0, l)), 1.0e-8);
  EXPECT_LT(rel_error(p.HF_x_u(x, xd, u, 0.0, l), p.Base::HF_x_u(x, xd, u, 0.0, l)), 1.0e-8);
}

TEST(Collocation, DefaultsMatchExactDerivatives) {
  // The finite differences defaults of the problem must agree with the exact derivatives
  VanDerPolOCP exact(1.0);
  VanDerPolOCPValuesOnly approx(1.0);
  Eigen::Vector<Real, 2> const x(0.3, -0.7), y(1.1, 0.2);
  Eigen::Vector<Real, 1> const u(0.4);
  VectorX const l{VectorX::Constant(2, 1.3)}, m{VectorX::Constant(1, -0.8)};
  EXPECT_LT(rel_error(approx.mayer_gradient(x, y), exact.mayer_gradient(x, y)), 1.0e-8);
  EXPECT_LT(rel_error(approx.mayer_hessian(x, y), exact.mayer_hessian(x, y)), 1.0e-4);
  EXPECT_LT(rel_error(approx.lagrange_gradient(x, u, 0.0), exact.lagrange_gradient(x, u, 0.0)), 1.0e-8);
  EXPECT_LT(rel_error(approx.lagrange_hessian(x, u, 0.0), exact.lagrange_hessian(x, u, 0.0)), 1.0e-4);
  EXPECT_LT(rel_error(approx.boundary_conditions_jacobian(x, y), exact.boundary_conditions_jacobian(x, y)), 1.0e-8);
  EXPECT_LT(rel_error(approx.boundary_conditions_hessian(x, y, l), exact.boundary_conditions_hessian(x, y, l)), 1.0e-4);
  EXPECT_LT(rel_error(approx.path_constraints_jacobian(x, u, 0.0), exact.path_constraints_jacobian(x, u, 0.0)), 1.0e-8);
  EXPECT_LT(rel_error(approx.path_constraints_hessian(x, u, 0.0, m), exact.path_constraints_hessian(x, u, 0.0, m)), 1.0e-4);

  // Controlled system Hessians defaults against the exact ones
  VanDerPol vdp;
  SemiLinearDAE dae;
  Eigen::Vector<Real, 2> const lam(0.6, -1.4), xd(0.2, 0.9);
  auto const & base = static_cast<Controlled<Real, 2, 1> const &>(vdp);
  EXPECT_LT(rel_error(vdp.Controlled<Real, 2, 1>::HF_x_x(x, xd, u, 0.0, lam), base.HF_x_x(x, xd, u, 0.0, lam)), 1.0e-8);
  EXPECT_LT(rel_error(dae.HF_x_x(x, xd, u, 0.0, lam), MatrixX((Eigen::Matrix<Real, 2, 2>() << -2.0*lam(1), 0.0, 0.0, 0.0).finished())), 1.0e-8);
  EXPECT_LT(dae.HF_x_x_dot(x, xd, u, 0.0, lam).norm(), 1.0e-8);
  EXPECT_LT(dae.HF_u_u(x, xd, u, 0.0, lam).norm(), 1.0e-8);
}

TEST(Collocation, SimulatedGuessSatisfiesDynamics) {
  // The forward simulation with the same Runge-Kutta method must satisfy stage and continuity rows
  auto check = [] (auto ocp, auto const & tableau, auto x0, Integer const n) {
    constexpr Integer S{std::decay_t<decltype(tableau)>::Vector::RowsAtCompileTime};
    using Ocp = typename decltype(ocp)::element_type;
    constexpr Integer N{Ocp::VectorF::RowsAtCompileTime}, U{Ocp::VectorU::RowsAtCompileTime};
    Collocation<Real, S, N, U> nlp(ocp, tableau, n);
    ASSERT_TRUE(nlp.simulate_guess(x0, [] (Real t) {return typename Ocp::VectorU(0.3*std::sin(t));}));
    VectorX const c{nlp.constraints(nlp.guess())};
    // Implicit stages are solved by the integrator Newton up to its tolerance (1e-12)
    EXPECT_LT(c.head(n*(N*S + N)).lpNorm<Eigen::Infinity>(), 1.0e-11) << tableau.name;
    EXPECT_LT((nlp.x(nlp.guess(), 0) - x0).norm(), 1.0e-15);
  };
  check(std::make_shared<VanDerPolOCP>(2.0), RadauIIA5Tableau<Real>(), Eigen::Vector<Real, 2>(1.0, 0.0), 10);
  check(std::make_shared<VanDerPolOCP>(2.0), RK4Tableau<Real>(), Eigen::Vector<Real, 2>(1.0, 0.0), 10);
  check(std::make_shared<VanDerPolOCP>(2.0), GaussLegendre4Tableau<Real>(), Eigen::Vector<Real, 2>(1.0, 0.0), 10);
  check(std::make_shared<SemiLinearDAEOCP>(), RadauIIA5Tableau<Real>(), Eigen::Vector<Real, 2>(0.5, 0.25), 10);
}

/*\
 |  Index-reduced pendulum formulations with the projection on the invariants
\*/

// Derivatives of the transcription, including the projection multipliers and the invariants rows
TEST(Collocation, InvariantsDerivatives) {
  check_transcription<3, 5, 1, 1>(std::make_shared<PendulumSwingUpOCP<PendulumIndex2<1>>>(2.0), RadauIIA5Tableau<Real>(), 3, 1.0e-6);
  check_transcription<3, 5, 1, 2>(std::make_shared<PendulumSwingUpOCP<PendulumIndex1<2>>>(2.0), RadauIIA5Tableau<Real>(), 3, 1.0e-6);
  check_transcription<3, 4, 1, 2>(std::make_shared<PendulumSwingUpOCP<PendulumIndex0<2>>>(2.0), RadauIIA5Tableau<Real>(), 3, 1.0e-5);
  check_transcription<2, 4, 1, 2>(std::make_shared<PendulumSwingUpOCP<PendulumIndex0<2>>>(2.0), RadauIIA3Tableau<Real>(), 4, 1.0e-5);
}

// The exact derivatives of the reduced formulations agree with the finite differences defaults
TEST(Collocation, ReducedPendulumExactDerivatives) {
  std::srand(5);
  Eigen::Vector<Real, 1> const u(0.4);

  PendulumIndex1<2> p1;
  using Base1 = Controlled<Real, 5, 1, 2>;
  Eigen::Vector<Real, 5> const x5{Eigen::Vector<Real, 5>::Random()}, xd5{Eigen::Vector<Real, 5>::Random()};
  Eigen::Vector<Real, 5> const w5{Eigen::Vector<Real, 5>::Random()};
  Eigen::Vector<Real, 2> const mu{Eigen::Vector<Real, 2>::Random()};
  EXPECT_LT(rel_error(p1.HF_x_x(x5, xd5, u, 0.0, w5), p1.Base1::HF_x_x(x5, xd5, u, 0.0, w5)), 1.0e-8);
  EXPECT_LT(rel_error(p1.HF_x_x_dot(x5, xd5, u, 0.0, w5), p1.Base1::HF_x_x_dot(x5, xd5, u, 0.0, w5)), 1.0e-8);
  EXPECT_LT(rel_error(p1.Hh_x_x(x5, 0.0, mu), p1.Base1::Hh_x_x(x5, 0.0, mu)), 1.0e-8);
  EXPECT_LT(p1.Base1::Th_x_x(x5, 0.0, mu, w5).norm(), 1.0e-8); // quadratic invariants

  PendulumIndex2<1> p2;
  using Base2 = Controlled<Real, 5, 1, 1>;
  EXPECT_LT(rel_error(p2.HF_x_x(x5, xd5, u, 0.0, w5), p2.Base2::HF_x_x(x5, xd5, u, 0.0, w5)), 1.0e-8);

  // Index 0: Jacobians against finite differences of f
  PendulumIndex0<2> p0;
  Eigen::Vector<Real, 4> x4{Eigen::Vector<Real, 4>::Random()};
  x4(Y) -= 1.5; // keep away from the origin, where lambda is singular
  MatrixX const Jx_fd{fd([&] (VectorX const & z) {return VectorX(p0.f(z, u, 0.0));}, VectorX(x4))};
  MatrixX const Ju_fd{fd([&] (VectorX const & z) {return VectorX(p0.f(x4, z, 0.0));}, VectorX(u))};
  EXPECT_LT(rel_error(p0.Jf_x(x4, u, 0.0), Jx_fd), 1.0e-8);
  EXPECT_LT(rel_error(p0.Jf_u(x4, u, 0.0), Ju_fd), 1.0e-8);
}

// The forward simulation projects on the invariants: all the dynamics constraints, including the
// projection and the invariants rows, are satisfied by the guess
TEST(Collocation, SimulatedGuessWithInvariants) {
  auto check = [] (auto ocp, auto const & x0) {
    using Ocp = typename decltype(ocp)::element_type;
    constexpr Integer N{Ocp::N}, M{Ocp::M}, S{3}, n{10};
    Collocation<Real, S, N, 1, M> nlp(ocp, RadauIIA5Tableau<Real>(), n);
    ASSERT_TRUE(nlp.simulate_guess(x0, [] (Real t) {return Eigen::Vector<Real, 1>(2.0*std::sin(3.0*t));}));
    VectorX const c{nlp.constraints(nlp.guess())};
    SCOPED_TRACE(ocp->name());
    EXPECT_LT(c.head(n*(N*S + N)).lpNorm<Eigen::Infinity>(), 1.0e-11);    // stages and projected continuity
    EXPECT_LT(c.tail(n*M).lpNorm<Eigen::Infinity>(), 1.0e-12);            // invariants
    for (Integer k{0}; k < n; ++k) {EXPECT_GT(nlp.mu(nlp.guess(), k).norm(), 0.0);} // the projection acts
  };
  PendulumParameters const p;
  check(std::make_shared<PendulumSwingUpOCP<PendulumIndex2<1>>>(2.0), p.hanging_at_rest<5>());
  check(std::make_shared<PendulumSwingUpOCP<PendulumIndex1<2>>>(2.0), p.hanging_at_rest<5>());
  check(std::make_shared<PendulumSwingUpOCP<PendulumIndex0<2>>>(2.0), p.hanging_at_rest<4>());
}

TEST(Collocation, Bounds) {
  auto ocp = std::make_shared<VanDerPolOCP>(1.0);
  Collocation<Real, 3, 2, 1> nlp(ocp, RadauIIA5Tableau<Real>(), 4);
  VectorX z_l, z_u, c_l, c_u;
  nlp.bounds(z_l, z_u, c_l, c_u);
  for (Integer k{0}; k < 4; ++k) {
    EXPECT_EQ(z_l(nlp.u_index(k)), -1.5);
    EXPECT_EQ(z_u(nlp.u_index(k)), 1.5);
    EXPECT_TRUE(std::isinf(z_l(nlp.K_index(k, 0))));
  }
  for (Integer k{0}; k <= 4; ++k) {
    EXPECT_TRUE(std::isinf(c_l(nlp.path_row(k))));
    EXPECT_EQ(c_u(nlp.path_row(k)), 4.0);
  }
  EXPECT_EQ(c_l.head(nlp.path_row(0)).norm(), 0.0);
  EXPECT_EQ(c_u.head(nlp.path_row(0)).norm(), 0.0);
}

/*\
 |  Static parameters
\*/

TEST(Collocation, ParametersDerivatives) {
  // Two parameters entering the dynamics, the costs, the boundary conditions, the path constraints
  // (at the nodes, at the stage points as well, or there only) and the pure state constraints: the
  // border of the Jacobian and of the Hessian, dense and with the structural patterns
  using Problem = ParametricOCP<2, 1, 0>;
  auto const ocp{std::make_shared<Problem>(std::make_shared<WithStateConstraints<VanDerPolOCP>>(1.0))};
  for (bool const sparse : {false, true}) {
    check_transcription<3, 2, 1, 0, 2>(ocp, RadauIIA5Tableau<Real>(), 3, 1.0e-6, false, sparse);
    check_transcription<3, 2, 1, 0, 2>(ocp, RadauIIA5Tableau<Real>(), 3, 1.0e-6, true, sparse);
    check_transcription<3, 2, 1, 0, 2>(ocp, RadauIIA5Tableau<Real>(), 3, 1.0e-6, true, sparse, false);
    check_transcription<2, 2, 1, 0, 2>(ocp, GaussLegendre4Tableau<Real>(), 4, 1.0e-6, true, sparse, false);
    check_transcription<4, 2, 1, 0, 2>(ocp, RK4Tableau<Real>(), 3, 1.0e-6, false, sparse);
  }
}

TEST(Collocation, ParametersWithInvariants) {
  // The same on the pendulum with invariants (projected at the nodes), a mixed constraint at the
  // stage points and pure state constraints at the nodes: the rows of the invariants do not depend
  // on the parameters, the other rows do
  using Base = WithStateConstraints<PendulumWithMixedPath<PendulumSwingUpOCP<PendulumIndex1<2>>>>;
  auto const ocp{std::make_shared<ParametricOCP<5, 1, 2>>(std::make_shared<Base>(2.0))};
  for (bool const sparse : {false, true}) {
    check_transcription<3, 5, 1, 2, 2>(ocp, RadauIIA5Tableau<Real>(), 3, 1.0e-5, false, sparse);
    check_transcription<3, 5, 1, 2, 2>(ocp, RadauIIA5Tableau<Real>(), 3, 1.0e-5, true, sparse);
    check_transcription<3, 5, 1, 2, 2>(ocp, RadauIIA5Tableau<Real>(), 3, 1.0e-5, true, sparse, false);
  }
}

TEST(Collocation, ParametersLayout) {
  // The parameters are the last variables, with their bounds, nominal magnitudes and guess, and enter
  // the rows through the parametric functions of the problem
  using Problem = ParametricOCP<2, 1, 0>;
  auto const base{std::make_shared<WithStateConstraints<VanDerPolOCP>>(1.0)};
  auto const ocp{std::make_shared<Problem>(base)};
  ocp->p_bounds(Eigen::Vector2d(-1.0, 0.5), Eigen::Vector2d(2.0, INFTY));
  ocp->nominal(Eigen::Vector2d::Ones(), Eigen::Vector<Real, 1>::Ones(), Eigen::Vector2d(4.0, 0.25));
  RadauIIA5Tableau<Real> const tableau;
  Integer const n{4};
  Collocation<Real, 3, 2, 1, 0, 2> nlp(ocp, tableau, n);
  Collocation<Real, 3, 2, 1> nlp_base(base, tableau, n);
  EXPECT_EQ(nlp.variables_number(), nlp_base.variables_number() + 2);
  EXPECT_EQ(nlp.constraints_number(), nlp_base.constraints_number());
  EXPECT_EQ(nlp.p_index(), nlp_base.variables_number());
  EXPECT_EQ(Problem::parameters_number(), 2);

  // Bounds and scaling
  VectorX z_l, z_u, c_l, c_u;
  nlp.bounds(z_l, z_u, c_l, c_u);
  EXPECT_EQ(z_l.tail(2), Eigen::Vector2d(-1.0, 0.5));
  EXPECT_EQ(z_u(nlp.p_index()), 2.0);
  EXPECT_TRUE(std::isinf(z_u(nlp.p_index() + 1)));
  EXPECT_FALSE(nlp.scaled()); // not enabled
  nlp.enable_scaling();
  EXPECT_TRUE(nlp.scaled());  // the nominal magnitudes of the parameters only differ from one
  VectorX z_s, c_s;
  nlp.scaling(z_s, c_s);
  EXPECT_EQ(z_s.tail(2), Eigen::Vector2d(0.25, 4.0));
  EXPECT_EQ(z_s.head(nlp.p_index()), VectorX::Ones(nlp.p_index()));

  // Guess: the overloads without the parameters keep their guess
  Eigen::Vector2d const p_guess(0.3, 0.7);
  auto const x_guess = [] (Real t) {return Eigen::Vector2d(t, 1.0 - t);};
  auto const u_guess = [] (Real) {return Eigen::Vector<Real, 1>(0.2);};
  EXPECT_EQ(nlp.p(nlp.guess()), Eigen::Vector2d::Zero());
  nlp.guess(x_guess, u_guess, p_guess);
  EXPECT_EQ(nlp.p(nlp.guess()), p_guess);
  nlp.guess(x_guess, u_guess);
  EXPECT_EQ(nlp.p(nlp.guess()), p_guess);
  ASSERT_TRUE(nlp.simulate_guess(Eigen::Vector2d(1.0, 0.0), u_guess, Eigen::Vector2d(-0.2, 0.4)));
  EXPECT_EQ(nlp.p(nlp.guess()), Eigen::Vector2d(-0.2, 0.4));
  EXPECT_LT(nlp.constraints(nlp.guess()).head(n*(2*3 + 2)).lpNorm<Eigen::Infinity>(), 1.0e-11);

  // Rows at a random point, with the parameters of the variables
  std::srand(17);
  VectorX const z{VectorX::Random(nlp.variables_number())};
  Eigen::Vector2d const p{nlp.p(z)};
  VectorX const c{nlp.constraints(z)};
  Real const h{(ocp->t_end() - ocp->t_ini())/n};
  for (Integer k{0}; k < n; ++k) {
    Eigen::Vector2d const x_k{nlp.x(z, k)};
    Eigen::Vector<Real, 1> const u_k{nlp.u(z, k)};
    auto const K_k{nlp.K(z, k)};
    for (Integer i{0}; i < 3; ++i) {
      Eigen::Vector2d const x_i{x_k + K_k*tableau.A.row(i).transpose()};
      Real const t_i{(k + tableau.c(i))*h};
      EXPECT_LT((c.segment<2>(nlp.stage_row(k, i)) - ocp->parametric_dae(x_i, K_k.col(i)/h, u_k, p, t_i)).norm(), 1.0e-14);
    }
    EXPECT_NEAR(c(nlp.path_row(k)), ocp->parametric_path_constraints(x_k, u_k, p, k*h)(0), 1.0e-14);
    EXPECT_LT((c.segment<2>(nlp.state_row(k)) - ocp->parametric_state_constraints(x_k, p, k*h)).norm(), 1.0e-14);
  }
  EXPECT_LT((c.segment<2>(nlp.boundary_row()) - ocp->parametric_boundary_conditions(nlp.x(z, 0), nlp.x(z, n), p)).norm(), 1.0e-14);

  // The multipliers of the boundary conditions and of the bounds on the parameters
  VectorX const lambda{VectorX::Random(nlp.constraints_number())};
  VectorX const z_lower{VectorX::Random(nlp.variables_number())}, z_upper{VectorX::Random(nlp.variables_number())};
  auto const m{nlp.multipliers(lambda)};
  EXPECT_EQ(m.boundary, lambda.segment(nlp.boundary_row(), 2));
  EXPECT_TRUE(m.parameters.hasNaN());
  auto const m_bounds{nlp.multipliers(lambda, z_lower, z_upper)};
  EXPECT_EQ(m_bounds.parameters, Eigen::Vector2d(z_upper.tail(2) - z_lower.tail(2)));
}

TEST(Collocation, ParametersDefaults) {
  // With parameters, the derivatives of the parametric functions default to finite differences of
  // their values (here the exact values of ParametricOCP, against its exact derivatives)
  using Problem = ParametricOCP<2, 1, 0>;
  using Defaults = OptimalControlProblem<Real, 2, 1, 0, 2>;
  Problem const ocp(std::make_shared<WithStateConstraints<VanDerPolOCP>>(1.0));
  std::srand(19);
  Eigen::Vector2d const x{Eigen::Vector2d::Random()}, y{Eigen::Vector2d::Random()}, p{Eigen::Vector2d::Random()};
  Eigen::Vector<Real, 1> const u(0.4);
  VectorX const l_b{VectorX::Random(2)}, l_g{VectorX::Random(1)}, l_q{VectorX::Random(2)};
  Eigen::Vector2d const l_f{Eigen::Vector2d::Random()};
  Real const t{0.3};
  EXPECT_LT(rel_error(ocp.Defaults::parametric_dae_jacobian(x, y, u, p, t), ocp.parametric_dae_jacobian(x, y, u, p, t)), 1.0e-8);
  EXPECT_LT(rel_error(ocp.Defaults::parametric_dae_hessian(x, y, u, p, t, l_f), ocp.parametric_dae_hessian(x, y, u, p, t, l_f)), 1.0e-6);
  EXPECT_LT(rel_error(ocp.Defaults::parametric_mayer_gradient(x, y, p), ocp.parametric_mayer_gradient(x, y, p)), 1.0e-8);
  EXPECT_LT(rel_error(ocp.Defaults::parametric_mayer_hessian(x, y, p), ocp.parametric_mayer_hessian(x, y, p)), 1.0e-6);
  EXPECT_LT(rel_error(ocp.Defaults::parametric_lagrange_gradient(x, u, p, t), ocp.parametric_lagrange_gradient(x, u, p, t)), 1.0e-8);
  EXPECT_LT(rel_error(ocp.Defaults::parametric_lagrange_hessian(x, u, p, t), ocp.parametric_lagrange_hessian(x, u, p, t)), 1.0e-6);
  EXPECT_LT(rel_error(ocp.Defaults::parametric_boundary_conditions_jacobian(x, y, p), ocp.parametric_boundary_conditions_jacobian(x, y, p)), 1.0e-8);
  EXPECT_LT(rel_error(ocp.Defaults::parametric_boundary_conditions_hessian(x, y, p, l_b), ocp.parametric_boundary_conditions_hessian(x, y, p, l_b)), 1.0e-6);
  EXPECT_LT(rel_error(ocp.Defaults::parametric_path_constraints_jacobian(x, u, p, t), ocp.parametric_path_constraints_jacobian(x, u, p, t)), 1.0e-8);
  EXPECT_LT(rel_error(ocp.Defaults::parametric_path_constraints_hessian(x, u, p, t, l_g), ocp.parametric_path_constraints_hessian(x, u, p, t, l_g)), 1.0e-6);
  EXPECT_LT(rel_error(ocp.Defaults::parametric_state_constraints_jacobian(x, p, t), ocp.parametric_state_constraints_jacobian(x, p, t)), 1.0e-8);
  EXPECT_LT(rel_error(ocp.Defaults::parametric_state_constraints_hessian(x, p, t, l_q), ocp.parametric_state_constraints_hessian(x, p, t, l_q)), 1.0e-6);

  // The values default to the functions without the parameters (which then do not enter)
  struct WithoutParameters : public Defaults
  {
    WithoutParameters() : Defaults("WithoutParameters", std::make_shared<VanDerPol>(), 0.0, 1.0) {}
    Real lagrange(VectorF const & x, VectorU const & u, Real t) const override {return x(0)*u(0) + t;}
    Integer state_constraints_number() const override {return 1;}
    VectorX state_constraints(VectorF const & x, Real) const override {return VectorX::Constant(1, x(1)*x(1));}
  } const free;
  EXPECT_EQ(free.parametric_lagrange(x, u, p, t), free.lagrange(x, u, t));
  EXPECT_EQ(free.parametric_lagrange(x, u, Eigen::Vector2d::Zero(), t), free.lagrange(x, u, t));
  EXPECT_EQ(free.parametric_state_constraints(x, p, t), free.state_constraints(x, t));
  EXPECT_EQ(free.parametric_dae(x, y, u, p, t), free.system()->F(x, y, u, t));
  EXPECT_LT(free.parametric_lagrange_gradient(x, u, p, t).tail<2>().norm(), 1.0e-10); // p does not enter
}

TEST(Collocation, WithoutParametersForwards) {
  // Without parameters, the parametric functions are exactly the functions without them and the
  // derivatives of the system, so that the transcription of a problem is unchanged
  VanDerPolOCP const ocp(1.0);
  auto const & sys{*ocp.system()};
  Eigen::Vector2d const x(0.3, -0.7), y(1.1, 0.2), l(0.6, -1.4);
  Eigen::Vector<Real, 1> const u(0.4);
  Eigen::Vector<Real, 0> const p;
  VectorX const l_b{{1.3, -0.8}}, l_g{{0.5}};
  Eigen::Matrix<Real, 2, 5> J;
  J << sys.JF_x(x, y, u, 0.2), sys.JF_x_dot(x, y, u, 0.2), sys.JF_u(x, y, u, 0.2);
  EXPECT_EQ(ocp.parametric_dae(x, y, u, p, 0.2), sys.F(x, y, u, 0.2));
  EXPECT_EQ(ocp.parametric_dae_jacobian(x, y, u, p, 0.2), J);
  Eigen::Matrix<Real, 5, 5> const W{ocp.parametric_dae_hessian(x, y, u, p, 0.2, l)};
  EXPECT_EQ(W.topLeftCorner(2, 2), sys.HF_x_x(x, y, u, 0.2, l));
  EXPECT_EQ(W.block(0, 4, 2, 1), sys.HF_x_u(x, y, u, 0.2, l));
  EXPECT_EQ(ocp.parametric_mayer(x, y, p), ocp.mayer(x, y));
  EXPECT_EQ(ocp.parametric_mayer_gradient(x, y, p), ocp.mayer_gradient(x, y));
  EXPECT_EQ(ocp.parametric_mayer_hessian(x, y, p), ocp.mayer_hessian(x, y));
  EXPECT_EQ(ocp.parametric_lagrange_gradient(x, u, p, 0.2), ocp.lagrange_gradient(x, u, 0.2));
  EXPECT_EQ(ocp.parametric_lagrange_hessian(x, u, p, 0.2), ocp.lagrange_hessian(x, u, 0.2));
  EXPECT_EQ(ocp.parametric_boundary_conditions(x, y, p), ocp.boundary_conditions(x, y));
  EXPECT_EQ(ocp.parametric_boundary_conditions_jacobian(x, y, p), ocp.boundary_conditions_jacobian(x, y));
  EXPECT_EQ(ocp.parametric_boundary_conditions_hessian(x, y, p, l_b), ocp.boundary_conditions_hessian(x, y, l_b));
  EXPECT_EQ(ocp.parametric_path_constraints(x, u, p, 0.2), ocp.path_constraints(x, u, 0.2));
  EXPECT_EQ(ocp.parametric_path_constraints_jacobian(x, u, p, 0.2), ocp.path_constraints_jacobian(x, u, 0.2));
  EXPECT_EQ(ocp.parametric_path_constraints_hessian(x, u, p, 0.2, l_g), ocp.path_constraints_hessian(x, u, 0.2, l_g));
  EXPECT_EQ(VanDerPolOCP::parameters_number(), 0);
}

int main(int argc, char **argv) {
  testing::InitGoogleTest(&argc, argv);
  return RUN_ALL_TESTS();
}
