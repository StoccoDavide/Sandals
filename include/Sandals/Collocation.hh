/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * *\
 * Copyright (c) 2025, Davide Stocco and Enrico Bertolazzi.                                      *
 *                                                                                               *
 * The Sandals project is distributed under the BSD 2-Clause License.                            *
 *                                                                                               *
 * Davide Stocco                                                               Enrico Bertolazzi *
 * University of Trento                                                     University of Trento *
 * e-mail: davide.stocco@unitn.it                             e-mail: enrico.bertolazzi@unitn.it *
\* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#pragma once

#ifndef SANDALS_COLLOCATION_HH
#define SANDALS_COLLOCATION_HH

#include <Eigen/Sparse>

#include <Sandals.hh>
#include <Sandals/Tableau.hh>
#include <Sandals/RungeKutta.hh>
#include <Sandals/System/Implicit.hh>
#include <Sandals/OptimalControl.hh>

namespace Sandals
{

  /*\
   |    ____      _ _                 _   _
   |   / ___|___ | | | ___   ___ __ _| |_(_) ___  _ __
   |  | |   / _ \| | |/ _ \ / __/ _` | __| |/ _ \| '_ \
   |  | |__| (_) | | | (_) | (_| (_| | |_| | (_) | | | |
   |   \____\___/|_|_|\___/ \___\__,_|\__|_|\___/|_| |_|
   |
  \*/

  /**
  * \brief Direct collocation transcription of an optimal control problem with a Runge-Kutta method.
  *
  * The optimal control problem is transcribed into a sparse nonlinear program (NLP) on the mesh
  * \f$ t_0 < t_1 < \dots < t_n \f$, with step \f$ h_k = t_{k+1} - t_k \f$. Each interval holds the
  * states \f$ \mathbf{x}_k \f$, the stage variables \f$ \mathbf{K}_k = [\mathbf{K}_{k,1}, \dots,
  * \mathbf{K}_{k,S}] \f$ (with \f$ \mathbf{K}_{k,i} = h_k \mathbf{x}^{\prime}_{k,i} \f$, as in the
  * Runge-Kutta integrators), and piecewise-constant controls \f$ \mathbf{u}_k \f$. The final states
  * \f$ \mathbf{x}_n \f$ close the variables vector
  *
  * \f[
  * \mathbf{z} = [\mathbf{x}_0, \mathbf{K}_0, \mathbf{u}_0, \dots, \mathbf{x}_{n-1}, \mathbf{K}_{n-1},
  * \mathbf{u}_{n-1}, \mathbf{x}_n] \text{.}
  * \f]
  *
  * The constraints are, for each interval, the stage equations and the continuity conditions
  *
  * \f[
  * \mathbf{F}\left(\mathbf{x}_k + \textstyle\sum_j a_{ij}\mathbf{K}_{k,j}, \mathbf{K}_{k,i}/h_k,
  * \mathbf{u}_k, t_k + c_i h_k\right) = \mathbf{0}, \quad \mathbf{x}_k + \textstyle\sum_i b_i
  * \mathbf{K}_{k,i} - \mathbf{x}_{k+1} = \mathbf{0} \text{,}
  * \f]
  *
  * followed by the boundary conditions, the path constraints at every mesh node (at the last node
  * the controls of the last interval are used; a row is imposed where its bounds are not both
  * infinite, see Sandals::OptimalControlProblem::stage_path_constraints_lower()), the pure state
  * constraints \f$ \mathbf{q}(\mathbf{x}_k, t_k) \f$ at every mesh node \f$ k = 0, \dots, n \f$ and,
  * optionally (see enable_stage_path()), the path constraints at every stage point (and then, if
  * asked, at the stage points only). The constraints vector is
  *
  * \f[
  * \mathbf{c} = [\text{dynamics}, \text{boundary}, \mathbf{g}\text{ at the nodes}, \mathbf{q}\text{ at
  * the nodes}, \mathbf{g}\text{ at the stage points}, \text{invariants}] \text{,}
  * \f]
  *
  * whose multipliers are read as those of the continuous problem by multipliers(). The Lagrange term
  * is integrated with the quadrature of the tableau at the stage nodes. The first derivatives (gradient and Jacobian) and the second
  * derivatives (Hessian of the Lagrangian, lower triangle) are exact up to the derivatives provided
  * by the system and the problem. The sparsity patterns are fixed and computed once.
  *
  * <b>Invariants.</b> If the system has \f$ M \f$ invariants \f$ \mathbf{h}(\mathbf{x}, t) = \mathbf{0}
  * \f$ (e.g., after an index reduction), imposing them on top of the dynamics would make the
  * constraints overdetermined (rectangular, with redundant equations that violate the LICQ). Instead,
  * the end point of each step is projected on the invariants manifold, as the integrators do, and
  * the optimality conditions of the projection replace the continuity conditions
  *
  * \f[
  * \mathbf{x}_k + \textstyle\sum_i b_i\mathbf{K}_{k,i} - \mathbf{x}_{k+1} - \mathbf{Jh}_{\mathbf{x}}(
  * \mathbf{x}_{k+1}, t_{k+1})^\top\boldsymbol{\mu}_{k+1} = \mathbf{0}, \quad \mathbf{h}(\mathbf{x}_{k+1},
  * t_{k+1}) = \mathbf{0} \text{,}
  * \f]
  *
  * with the projection multipliers \f$ \boldsymbol{\mu}_{k+1} \f$ appended to the variables. The
  * system stays square, the invariants hold exactly at the nodes \f$ t_1, \dots, t_n \f$, and \f$
  * \boldsymbol{\mu} \to \mathbf{0} \f$ as the mesh is refined (the projection correction is of the
  * order of the local error). The variables and constraints vectors become
  *
  * \f[
  * \mathbf{z} = [\dots, \mathbf{x}_n, \boldsymbol{\mu}_1, \dots, \boldsymbol{\mu}_n], \quad
  * \mathbf{c} = [\text{dynamics}, \text{boundary}, \text{path}, \text{state}, \mathbf{h}(\mathbf{x}_1),
  * \dots, \mathbf{h}(\mathbf{x}_n)] \text{.}
  * \f]
  *
  * <b>Static parameters.</b> The \f$ N_p \f$ parameters \f$ \mathbf{p} \f$ of the problem (see
  * Sandals::OptimalControlProblem), constant over the horizon, close the variables vector,
  *
  * \f[
  * \mathbf{z} = [\dots, \mathbf{x}_n, \boldsymbol{\mu}_1, \dots, \boldsymbol{\mu}_n, \mathbf{p}] \text{,}
  * \f]
  *
  * with their bounds, nominal magnitudes and guess. They enter the stage equations, the Lagrange term
  * at the stages, the path and pure state constraints at every point, the Mayer term and the
  * boundary conditions (not the invariants, see Sandals::OptimalControlProblem): the Jacobian has a
  * dense border of \f$ N_p \f$ columns, and the Hessian a border of \f$ N_p \f$ rows, coupling them with
  * the variables of every interval and with the boundary states, plus their own \f$ N_p \times N_p \f$
  * block. Seen from an interval, the parameters are \f$ N_p \f$ more variables of its block,
  * \f$ (\mathbf{x}_k, \mathbf{K}_k, \mathbf{u}_k, \mathbf{p}) \f$, shared by all the intervals: the
  * derivatives of an interval are computed in these extended variables, and scattered to the interval
  * block, to the border, and to the parameters block. Without parameters (\f$ N_p = 0 \f$, the
  * default) the extension is empty, and the transcription is unchanged.
  *
  * \note For DAEs the initial states must be consistent: the boundary conditions must also fix the
  * initial value of the algebraic states (e.g., by imposing the algebraic equations at \f$ t_0 \f$).
  * With stiffly accurate methods (e.g., RadauIIA) the algebraic part of \f$ \mathbf{x}_0 \f$ only
  * enters through the stage values, so leaving it free makes the NLP singular. Likewise, the
  * invariants are not imposed at \f$ t_0 \f$: the boundary conditions must satisfy them.
  * \tparam Real The scalar number type.
  * \tparam S The number of stages of the Runge-Kutta method.
  * \tparam N The dimension of the ODE/DAE system.
  * \tparam U The number of controls.
  * \tparam M The number of invariants of the system.
  * \tparam NP The number of static parameters of the problem.
  */
  template <typename Real, Integer S, Integer N, Integer U, Integer M = 0, Integer NP = 0>
  class Collocation
  {
  public:
    using Problem    = OptimalControlProblem<Real, N, U, M, NP>; /**< Optimal control problem type. */
    using ProblemPtr = std::shared_ptr<Problem>; /**< Optimal control problem shared pointer type. */
    using VectorF    = Eigen::Vector<Real, N>; /**< States vector type. */
    using VectorU    = Eigen::Vector<Real, U>; /**< Controls vector type. */
    using VectorH    = Eigen::Vector<Real, M>; /**< Invariants (and projection multipliers) vector type. */
    using VectorPar  = Eigen::Vector<Real, NP>; /**< Static parameters vector type. */
    using MatrixJH   = Eigen::Matrix<Real, M, N>; /**< Invariants Jacobian type. */
    using MatrixF    = Eigen::Matrix<Real, N, N>; /**< States matrix type. */
    using MatrixK    = Eigen::Matrix<Real, N, S>; /**< Stage variables matrix type. */
    using VectorX    = Eigen::Vector<Real, Eigen::Dynamic>; /**< Dynamic vector type. */
    using MatrixX    = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>; /**< Dynamic matrix type. */
    using MatrixXN   = Eigen::Matrix<Real, N, Eigen::Dynamic>; /**< States trajectory type. */
    using MatrixXU   = Eigen::Matrix<Real, U, Eigen::Dynamic>; /**< Controls trajectory type. */
    using FunctionX  = std::function<VectorF(Real const)>; /**< States guess function type. */
    using FunctionU  = std::function<VectorU(Real const)>; /**< Controls guess function type. */

    static constexpr Integer D{N + N*S + U}; /**< Number of variables per interval. */
    static constexpr Integer C{N*S + N};     /**< Number of dynamics constraints per interval. */
    static constexpr Integer E{D + NP};      /**< Number of variables of an interval extended by the parameters. */

  private:
    using Index = std::pair<Integer, Integer>;

    ProblemPtr       m_problem;  /**< Optimal control problem. */
    Tableau<Real, S> m_tableau;  /**< Butcher tableau of the collocation method. */
    VectorX          m_t_mesh;   /**< Mesh of the independent variable. */
    Integer          m_n{0};     /**< Number of intervals. */
    Integer          m_nb{0};    /**< Number of boundary conditions. */
    Integer          m_ng{0};    /**< Number of path constraints. */
    Integer          m_nq{0};    /**< Number of pure state constraints. */
    std::vector<Integer> m_node_rows;  /**< The path constraints imposed at the nodes (bounds not both infinite). */
    std::vector<Integer> m_stage_rows; /**< The path constraints imposed at the stage points (when enabled). */
    VectorX          m_guess;    /**< Initial guess of the NLP variables. */

    bool                    m_scaling{false}; /**< Scale the NLP by the nominal magnitudes of the problem. */
    bool                    m_sparsity{false}; /**< Use the structural patterns of the problem (otherwise dense blocks). */
    bool                    m_stage_path{false}; /**< Impose the path constraints also at the stage points. */
    bool                    m_node_path{true};   /**< Impose the path constraints at the nodes. */
    using MatrixXb = Eigen::Matrix<bool, Eigen::Dynamic, Eigen::Dynamic>;
    std::array<MatrixXb, S> m_stage_pattern;    /**< Pattern of each stage block of the Jacobian (N x E). */
    MatrixXb                m_interval_pattern; /**< Pattern of the Hessian of an interval in its variables extended by the parameters (E x E). */
    MatrixXb                m_path_jpattern;    /**< Pattern of the path constraints Jacobian (NG x (N+U+NP)). */
    MatrixXb                m_path_hpattern;    /**< Pattern of the path constraints Hessian ((N+U+NP) x (N+U+NP)). */
    std::array<MatrixXb, S> m_stage_path_pattern; /**< Pattern of the path constraints at each stage point (NG x E). */
    MatrixXb                m_state_jpattern;   /**< Pattern of the pure state constraints Jacobian (NQ x (N+NP)). */
    MatrixXb                m_state_hpattern;   /**< Pattern of the pure state constraints Hessian ((N+NP) x (N+NP)). */
    MatrixXb                m_inv_jpattern;     /**< Pattern of the invariants Jacobian (M x N). */
    MatrixXb                m_cont_pattern;     /**< Pattern of the projected continuity block on x_{k+1} (N x N). */
    MatrixXb                m_bound_jpattern;   /**< Pattern of the boundary conditions Jacobian (NB x (2N+NP)). */
    MatrixXb                m_bound_hpattern;   /**< Pattern of the Mayer and boundary Hessian ((2N+NP) x (2N+NP)). */
    std::vector<Integer>    m_jac_rows;  /**< Jacobian sparsity rows. */
    std::vector<Integer>    m_jac_cols;  /**< Jacobian sparsity columns. */
    std::vector<Integer>    m_hess_rows; /**< Hessian (lower triangle) sparsity rows. */
    std::vector<Integer>    m_hess_cols; /**< Hessian (lower triangle) sparsity columns. */
    std::map<Index, Integer> m_hess_map; /**< Hessian (row, column) to nonzero index map. */

    /** Entry of the Hessian block of an interval: its local (row, column) and its offset in the block. */
    struct IntervalEntry {Integer row; Integer col; Integer offset;};
    std::vector<IntervalEntry> m_interval_entries; /**< Lower-triangle entries of the Hessian block of an interval. */
    std::vector<IntervalEntry> m_border_entries;   /**< Entries of the border of an interval (rows of the parameters, local row a < NP, column c < D). */
    Integer                    m_border_start{0};  /**< Offset of the border entries of the first interval (after all the interval blocks). */

  public:
    /**
    * Class constructor for the collocation transcription on a given mesh.
    * \param[in] t_problem The optimal control problem.
    * \param[in] t_tableau The Butcher tableau of the collocation method.
    * \param[in] t_t_mesh The mesh, from the initial to the final time of the problem.
    */
    Collocation(ProblemPtr t_problem, Tableau<Real, S> const & t_tableau, VectorX const & t_t_mesh)
      : m_problem(t_problem), m_tableau(t_tableau), m_t_mesh(t_t_mesh)
    {
      #define CMD "Sandals::Collocation::Collocation(...): "
      SANDALS_ASSERT(this->m_t_mesh.size() >= 2, CMD "at least two mesh points are required.");
      SANDALS_ASSERT(std::abs(this->m_t_mesh(0) - t_problem->t_ini()) < 1.0e-12 &&
        std::abs(this->m_t_mesh(this->m_t_mesh.size()-1) - t_problem->t_end()) < 1.0e-12,
        CMD "the mesh must span the problem time interval.");
      for (Integer k{0}; k < this->m_t_mesh.size()-1; ++k) {
        SANDALS_ASSERT(this->m_t_mesh(k+1) > this->m_t_mesh(k), CMD "the mesh must be increasing.");
      }
      #undef CMD
      this->m_n  = static_cast<Integer>(this->m_t_mesh.size()) - 1;
      this->m_nb = t_problem->boundary_conditions_number();
      this->m_ng = t_problem->path_constraints_number();
      this->m_nq = t_problem->state_constraints_number();
      this->select_path_rows();
      this->build_patterns();
      this->build_jacobian_structure();
      this->build_hessian_structure();
      this->m_guess = VectorX::Zero(this->variables_number());
    }

    /**
    * Class constructor for the collocation transcription on a uniform mesh.
    * \param[in] t_problem The optimal control problem.
    * \param[in] t_tableau The Butcher tableau of the collocation method.
    * \param[in] t_intervals The number of mesh intervals.
    */
    Collocation(ProblemPtr t_problem, Tableau<Real, S> const & t_tableau, Integer const t_intervals)
      : Collocation(t_problem, t_tableau, VectorX::LinSpaced(t_intervals + 1, t_problem->t_ini(), t_problem->t_end()))
    {}

    /** \return The optimal control problem. */
    ProblemPtr const & problem() const {return this->m_problem;}

    /** \return The Butcher tableau. */
    Tableau<Real, S> const & tableau() const {return this->m_tableau;}

    /** \return The mesh. */
    VectorX const & t_mesh() const {return this->m_t_mesh;}

    /** \return The number of mesh intervals \f$ n \f$. */
    Integer intervals() const {return this->m_n;}

    /** \return The number of NLP variables. */
    Integer variables_number() const {return this->m_n*D + N + this->m_n*M + NP;}

    /** \return The number of NLP constraints. */
    Integer constraints_number() const
    {
      return this->m_n*C + this->m_nb + (this->m_n + 1)*(this->node_path_number() + this->m_nq) +
        this->stage_path_number() + this->m_n*M;
    }

    /**
    * Enable (or disable) the scaling of the NLP by the nominal magnitudes of the problem (see
    * Sandals::OptimalControlProblem::nominal()). It is off by default, so that the transcription of a
    * problem does not change with its nominal magnitudes unless asked; a problem without nominal
    * magnitudes is not scaled.
    * \param[in] t_enable Whether the NLP is scaled.
    */
    void enable_scaling(bool const t_enable = true) {this->m_scaling = t_enable;}

    /**
    * Enable (or disable) the structural sparsity of the problem (see
    * Sandals::OptimalControlProblem::dae_jacobian_pattern() and the other patterns): the blocks of the
    * Jacobian and of the Hessian store only the entries that may be nonzero. It is off by default
    * (dense blocks): the solution is the same, but the factorization order of the KKT systems, and
    * so the path of the solver, may change. The sparsity patterns are rebuilt.
    * \param[in] t_enable Whether the structural sparsity is used.
    */
    void enable_sparsity(bool const t_enable = true)
    {
      this->m_sparsity = t_enable;
      this->build_patterns();
      this->build_jacobian_structure();
      this->build_hessian_structure();
    }

    /**
    * Enable (or disable) the path constraints at the stage points \f$ t_k + c_i h_k \f$, besides the
    * mesh nodes, with the stage values \f$ \mathbf{x}_k + \sum_j a_{ij}\mathbf{K}_{k,j} \f$ and the
    * controls \f$ \mathbf{u}_k \f$ of the interval. It is off by default. When the path constraints
    * involve states that vary within an interval (e.g., a bound on a thrust that depends on the
    * algebraic states), imposing them only at the nodes lets them be violated between the nodes.
    *
    * The path constraints can also be kept off the nodes altogether (t_nodes false), which is the
    * natural place of the mixed constraints: a node pairs the states at the end of an interval with
    * the controls of the next one, and the multipliers at the stage points approximate a density
    * (see multipliers()). The constraints on the states only belong to the nodes instead, as pure
    * state constraints (see Sandals::OptimalControlProblem::state_constraints_number()). Disabling
    * the stage points restores the path constraints at the nodes, so that they are never dropped
    * altogether.
    * \param[in] t_enable Whether the path constraints are also imposed at the stage points.
    * \param[in] t_nodes Whether the path constraints are (still) imposed at the nodes (default true,
    * ignored when the stage points are disabled).
    */
    void enable_stage_path(bool const t_enable = true, bool const t_nodes = true)
    {
      this->m_stage_path = t_enable;
      this->m_node_path  = t_nodes || !t_enable;
      this->select_path_rows();
      this->build_patterns();
      this->build_jacobian_structure();
      this->build_hessian_structure();
    }

    /** \return The number of path constraints imposed at each node. */
    Integer node_path_number() const {return static_cast<Integer>(this->m_node_rows.size());}

    /** \return The number of path constraints imposed at each stage point (zero unless enabled). */
    Integer stage_point_path_number() const {return static_cast<Integer>(this->m_stage_rows.size());}

    /** \return The number of path constraints at the stage points (zero unless enabled). */
    Integer stage_path_number() const {return this->m_n*S*this->stage_point_path_number();}

    /** \return The path constraints imposed at the nodes (indices in the problem's path constraints). */
    std::vector<Integer> const & node_path_rows() const {return this->m_node_rows;}

    /** \return The path constraints imposed at the stage points (empty unless enabled). */
    std::vector<Integer> const & stage_path_rows() const {return this->m_stage_rows;}

    /** \return The number of pure state constraints \f$ n_q \f$, imposed at each node. */
    Integer state_constraints_number() const {return this->m_nq;}

    /** \return True if the scaling is enabled and the problem has nominal magnitudes other than one. */
    bool scaled() const
    {
      return this->m_scaling && (!(this->m_problem->x_nominal().array() == 1.0).all() || !(this->m_problem->u_nominal().array() == 1.0).all() ||
        !(this->m_problem->p_nominal().array() == 1.0).all());
    }

    /**
    * Structural scaling factors of the variables and of the constraints (the solver works on the
    * scaled ones), as in Sandals::MultipleShooting: the states, the stage variables (increments of the
    * states) and the controls by the inverse of their nominal magnitudes; the stage equations
    * (residuals of the states derivatives) and the continuity conditions (differences of states) as
    * the states; the parameters by the inverse of their nominal magnitudes. The multipliers of the
    * projections, the invariants, the boundary conditions, the path constraints and the pure state
    * constraints are not scaled here. The solver interface then scales down every row whose gradient
    * is large (see Sandals::nlp_scaling()).
    * \param[out] z_scale The variables scaling factors.
    * \param[out] c_scale The constraints scaling factors.
    */
    void scaling(VectorX & z_scale, VectorX & c_scale) const
    {
      VectorF const x_scale{this->m_problem->x_nominal().cwiseInverse()};
      VectorU const u_scale{this->m_problem->u_nominal().cwiseInverse()};
      z_scale = VectorX::Ones(this->variables_number());
      c_scale = VectorX::Ones(this->constraints_number());
      for (Integer k{0}; k <= this->m_n; ++k) {z_scale.template segment<N>(this->x_index(k)) = x_scale;}
      for (Integer k{0}; k < this->m_n; ++k) {
        for (Integer i{0}; i < S; ++i) {
          z_scale.template segment<N>(this->K_index(k, i)) = x_scale;
          c_scale.template segment<N>(this->stage_row(k, i)) = x_scale;
        }
        z_scale.template segment<U>(this->u_index(k)) = u_scale;
        c_scale.template segment<N>(this->continuity_row(k)) = x_scale;
      }
      z_scale.template segment<NP>(this->p_index()) = this->m_problem->p_nominal().cwiseInverse();
    }

    /** \return The number of nonzeros of the constraints Jacobian. */
    Integer jacobian_nnz() const {return static_cast<Integer>(this->m_jac_rows.size());}

    /** \return The number of nonzeros of the lower triangle of the Lagrangian Hessian. */
    Integer hessian_nnz() const {return static_cast<Integer>(this->m_hess_rows.size());}

    /** \return The Jacobian sparsity rows. */
    std::vector<Integer> const & jacobian_rows() const {return this->m_jac_rows;}

    /** \return The Jacobian sparsity columns. */
    std::vector<Integer> const & jacobian_cols() const {return this->m_jac_cols;}

    /** \return The Hessian (lower triangle) sparsity rows. */
    std::vector<Integer> const & hessian_rows() const {return this->m_hess_rows;}

    /** \return The Hessian (lower triangle) sparsity columns. */
    std::vector<Integer> const & hessian_cols() const {return this->m_hess_cols;}

    /** \param[in] k Mesh node index (\f$ 0 \leq k \leq n \f$). \return The index of \f$ \mathbf{x}_k \f$. */
    Integer x_index(Integer const k) const {return k*D;}

    /** \param[in] k Interval index. \param[in] i Stage index. \return The index of \f$ \mathbf{K}_{k,i} \f$. */
    Integer K_index(Integer const k, Integer const i) const {return k*D + N + i*N;}

    /** \param[in] k Interval index. \return The index of \f$ \mathbf{u}_k \f$. */
    Integer u_index(Integer const k) const {return k*D + N + N*S;}

    /**
    * \param[in] k Interval index.
    * \return The index of the projection multipliers \f$ \boldsymbol{\mu}_{k+1} \f$ (end of the interval).
    */
    Integer mu_index(Integer const k) const {return this->m_n*D + N + k*M;}

    /** \return The index of the static parameters \f$ \mathbf{p} \f$ (the last variables). */
    Integer p_index() const {return this->m_n*D + N + this->m_n*M;}

    /** \param[in] k Interval index. \param[in] i Stage index. \return The first row of the stage equations. */
    Integer stage_row(Integer const k, Integer const i) const {return k*C + i*N;}

    /** \param[in] k Interval index. \return The first row of the continuity conditions. */
    Integer continuity_row(Integer const k) const {return k*C + S*N;}

    /** \return The first row of the boundary conditions. */
    Integer boundary_row() const {return this->m_n*C;}

    /** \param[in] k Mesh node index. \return The first row of the path constraints at the node. */
    Integer path_row(Integer const k) const {return this->m_n*C + this->m_nb + k*this->node_path_number();}

    /**
    * \param[in] k Mesh node index (\f$ 0 \leq k \leq n \f$).
    * \return The first row of the pure state constraints \f$ \mathbf{q}(\mathbf{x}_k, t_k) \f$ at the
    * node (they follow the path constraints at the nodes).
    */
    Integer state_row(Integer const k) const {return this->path_row(this->m_n + 1) + k*this->m_nq;}

    /**
    * \param[in] k Interval index.
    * \return The first row of the invariants \f$ \mathbf{h}(\mathbf{x}_{k+1}) \f$ (end of the interval).
    */
    Integer invariants_row(Integer const k) const {return this->state_row(this->m_n + 1) + this->stage_path_number() + k*M;}

    /**
    * \param[in] k Interval index. \param[in] i Stage index.
    * \return The first row of the path constraints at the stage point (when enabled).
    */
    Integer stage_path_row(Integer const k, Integer const i) const
    {return this->state_row(this->m_n + 1) + (k*S + i)*this->stage_point_path_number();}

    /** \param[in] z NLP variables. \param[in] k Mesh node index. \return The states \f$ \mathbf{x}_k \f$. */
    VectorF x(VectorX const & z, Integer const k) const {return z.template segment<N>(this->x_index(k));}

    /** \param[in] z NLP variables. \param[in] k Interval index. \return The controls \f$ \mathbf{u}_k \f$. */
    VectorU u(VectorX const & z, Integer const k) const {return z.template segment<U>(this->u_index(k));}

    /** \param[in] z NLP variables. \param[in] k Interval index. \return The multipliers \f$ \boldsymbol{\mu}_{k+1} \f$. */
    VectorH mu(VectorX const & z, Integer const k) const {return z.template segment<M>(this->mu_index(k));}

    /** \param[in] z NLP variables. \return The static parameters \f$ \mathbf{p} \f$. */
    VectorPar p(VectorX const & z) const {return z.template segment<NP>(this->p_index());}

    /** \param[in] z NLP variables. \param[in] k Interval index. \return The stage variables \f$ \mathbf{K}_k \f$. */
    MatrixK K(VectorX const & z, Integer const k) const
    {return Eigen::Map<MatrixK const>(z.data() + this->K_index(k, 0));}

    /** \param[in] z NLP variables. \return The states on the mesh nodes (\f$ N \times (n+1) \f$). */
    MatrixXN x_mesh(VectorX const & z) const
    {
      MatrixXN X(N, this->m_n + 1);
      for (Integer k{0}; k <= this->m_n; ++k) {X.col(k) = this->x(z, k);}
      return X;
    }

    /** \param[in] z NLP variables. \return The piecewise-constant controls (\f$ U \times n \f$). */
    MatrixXU u_mesh(VectorX const & z) const
    {
      MatrixXU Uk(U, this->m_n);
      for (Integer k{0}; k < this->m_n; ++k) {Uk.col(k) = this->u(z, k);}
      return Uk;
    }

    /*\
     |  Initial guess
    \*/

    /** \return The initial guess of the NLP variables. */
    VectorX const & guess() const {return this->m_guess;}

    /** \param[in] t_guess The initial guess of the NLP variables. */
    void guess(VectorX const & t_guess)
    {
      SANDALS_ASSERT(t_guess.size() == this->variables_number(), "Sandals::Collocation::guess(...): wrong size.");
      this->m_guess = t_guess;
    }

    /**
    * Set the initial guess from states and controls functions of time. The stage variables are
    * initialized with the states increment over each interval (so the stage values interpolate the
    * nodes linearly). The guess of the parameters, if any, is left as it is (zero at the
    * construction), see the overload with the parameters.
    * \param[in] x_guess The states guess \f$ \mathbf{x}(t) \f$.
    * \param[in] u_guess The controls guess \f$ \mathbf{u}(t) \f$ (sampled at the intervals midpoints).
    */
    void guess(FunctionX const & x_guess, FunctionU const & u_guess)
    {this->guess(x_guess, u_guess, this->p(this->m_guess));}

    /**
    * Set the initial guess from states and controls functions of time, and the guess of the
    * parameters (see the overload without the parameters).
    * \param[in] x_guess The states guess \f$ \mathbf{x}(t) \f$.
    * \param[in] u_guess The controls guess \f$ \mathbf{u}(t) \f$ (sampled at the intervals midpoints).
    * \param[in] p_guess The parameters guess \f$ \mathbf{p} \f$.
    */
    void guess(FunctionX const & x_guess, FunctionU const & u_guess, VectorPar const & p_guess)
    {
      VectorX & z{this->m_guess};
      z.template segment<NP>(this->p_index()) = p_guess;
      for (Integer k{0}; k <= this->m_n; ++k) {z.template segment<N>(this->x_index(k)) = x_guess(this->m_t_mesh(k));}
      for (Integer k{0}; k < this->m_n; ++k) {
        Real const t_k{this->m_t_mesh(k)}, h_k{this->m_t_mesh(k+1) - t_k};
        VectorF const dx{x_guess(t_k + h_k) - x_guess(t_k)};
        for (Integer i{0}; i < S; ++i) {z.template segment<N>(this->K_index(k, i)) = dx;}
        z.template segment<U>(this->u_index(k)) = u_guess(t_k + h_k/Real(2.0));
        z.template segment<M>(this->mu_index(k)).setZero();
      }
    }

    /**
    * Set the initial guess by integrating the system forward with the same Runge-Kutta method, from
    * the given initial states and with the given (piecewise-constant) controls. If the system has
    * invariants, the end point of each step is projected on them. The resulting guess satisfies the
    * dynamics constraints (and the invariants). The parameters, if any, keep their guess (see the
    * overload with the parameters).
    * \param[in] x_ini The initial states \f$ \mathbf{x}_0 \f$ (should be consistent for DAEs).
    * \param[in] u_guess The controls guess \f$ \mathbf{u}(t) \f$ (sampled at the intervals midpoints).
    * \return True if the integration succeeded, false otherwise.
    */
    bool simulate_guess(VectorF const & x_ini, FunctionU const & u_guess)
    {return this->simulate_guess(x_ini, u_guess, this->p(this->m_guess));}

    /**
    * Set the initial guess by integrating the system forward with the given parameters (see the
    * overload without the parameters), which become the guess of the parameters.
    * \param[in] x_ini The initial states \f$ \mathbf{x}_0 \f$ (should be consistent for DAEs).
    * \param[in] u_guess The controls guess \f$ \mathbf{u}(t) \f$ (sampled at the intervals midpoints).
    * \param[in] p_guess The parameters guess \f$ \mathbf{p} \f$.
    * \return True if the integration succeeded, false otherwise.
    */
    bool simulate_guess(VectorF const & x_ini, FunctionU const & u_guess, VectorPar const & p_guess)
    {
      // The dynamics with the controls of the current interval and the given parameters
      Problem const & ocp{*this->m_problem};
      VectorU u_k;
      auto adapter = std::make_shared<ImplicitWrapper<Real, N, 0>>("CollocationGuess",
        [&] (VectorF const & x, VectorF const & x_dot, Real const t) {return ocp.parametric_dae(x, x_dot, u_k, p_guess, t);},
        [&] (VectorF const & x, VectorF const & x_dot, Real const t)
          {return MatrixF(ocp.parametric_dae_jacobian(x, x_dot, u_k, p_guess, t).template leftCols<N>());},
        [&] (VectorF const & x, VectorF const & x_dot, Real const t)
          {return MatrixF(ocp.parametric_dae_jacobian(x, x_dot, u_k, p_guess, t).template middleCols<N>(N));});
      RungeKutta<Real, S, N, 0> rk(this->m_tableau, adapter);
      rk.disable_adaptive_mode();
      rk.disable_projection();

      VectorX & z{this->m_guess};
      z.template segment<NP>(this->p_index()) = p_guess;
      VectorF x_k{x_ini}, x_new;
      MatrixK K;
      Real h_new;
      z.template segment<N>(this->x_index(0)) = x_k;
      for (Integer k{0}; k < this->m_n; ++k) {
        Real const t_k{this->m_t_mesh(k)}, h_k{this->m_t_mesh(k+1) - t_k};
        u_k = u_guess(t_k + h_k/Real(2.0));
        if (!rk.step(x_k, t_k, h_k, x_new, h_new, K)) {return false;}

        VectorH mu(VectorH::Zero());
        if constexpr (M > 0) {
          VectorF x_projected;
          if (!this->project(x_new, t_k + h_k, x_projected, mu)) {return false;}
          x_new = x_projected;
        }

        Eigen::Map<MatrixK>(z.data() + this->K_index(k, 0)) = K;
        z.template segment<U>(this->u_index(k)) = u_k;
        z.template segment<N>(this->x_index(k+1)) = x_new;
        z.template segment<M>(this->mu_index(k)) = mu;
        x_k = x_new;
      }
      return true;
    }

    /**
    * Project the states \f$ \widetilde{\mathbf{x}} \f$ on the invariants manifold, i.e., find the
    * closest point \f$ \mathbf{x} \f$ with \f$ \mathbf{h}(\mathbf{x}, t) = \mathbf{0} \f$. The
    * optimality conditions (the same imposed by the transcription)
    *
    * \f[
    * \mathbf{x} - \widetilde{\mathbf{x}} + \mathbf{Jh}_{\mathbf{x}}(\mathbf{x}, t)^\top\boldsymbol{\mu}
    * = \mathbf{0}, \quad \mathbf{h}(\mathbf{x}, t) = \mathbf{0}
    * \f]
    *
    * are solved with Newton's method, including the curvature term \f$ \mathbf{Hh}_{\mathbf{x}
    * \mathbf{x}}(\boldsymbol{\mu}) \f$ for quadratic convergence.
    * \param[in] x_tilde The states to be projected \f$ \widetilde{\mathbf{x}} \f$.
    * \param[in] t The independent variable (or time) \f$ t \f$.
    * \param[out] x The projected states \f$ \mathbf{x} \f$.
    * \param[out] mu The projection multipliers \f$ \boldsymbol{\mu} \f$.
    * \return True if the projection converged, false otherwise.
    */
    bool project(VectorF const & x_tilde, Real const t, VectorF & x, VectorH & mu) const
    {
      using VectorKKT = Eigen::Vector<Real, N+M>;
      using MatrixKKT = Eigen::Matrix<Real, N+M, N+M>;

      auto const & sys{this->m_problem->system()};
      Real const tolerance{1.0e-14 * std::max(Real(1.0), x_tilde.norm())};
      Integer const max_iterations{50};

      x = x_tilde;
      mu.setZero();
      for (Integer iteration{0}; iteration < max_iterations; ++iteration) {
        MatrixJH const Jh{sys->Jh_x(x, t)};
        VectorKKT residual;
        residual << x - x_tilde + Jh.transpose()*mu, sys->h(x, t);
        if (residual.template lpNorm<Eigen::Infinity>() <= tolerance) {return true;}

        MatrixKKT jacobian(MatrixKKT::Zero());
        jacobian.template topLeftCorner<N, N>() = MatrixF::Identity() + sys->Hh_x_x(x, t, mu);
        jacobian.template topRightCorner<N, M>() = Jh.transpose();
        jacobian.template bottomLeftCorner<M, N>() = Jh;
        VectorKKT const step{jacobian.fullPivLu().solve(-residual)};
        if (!step.allFinite()) {return false;}

        x  += step.template head<N>();
        mu += step.template tail<M>();
      }
      return false;
    }

    /*\
     |  Bounds
    \*/

    /**
    * Get the bounds of the NLP variables and constraints (infinite bounds are kept as infinity).
    * \param[out] z_lower Variables lower bounds.
    * \param[out] z_upper Variables upper bounds.
    * \param[out] c_lower Constraints lower bounds.
    * \param[out] c_upper Constraints upper bounds.
    */
    void bounds(VectorX & z_lower, VectorX & z_upper, VectorX & c_lower, VectorX & c_upper) const
    {
      Real const inf{std::numeric_limits<Real>::infinity()};
      z_lower = VectorX::Constant(this->variables_number(), -inf);
      z_upper = VectorX::Constant(this->variables_number(), inf);
      for (Integer k{0}; k <= this->m_n; ++k) {
        z_lower.template segment<N>(this->x_index(k)) = this->m_problem->x_lower();
        z_upper.template segment<N>(this->x_index(k)) = this->m_problem->x_upper();
      }
      for (Integer k{0}; k < this->m_n; ++k) {
        z_lower.template segment<U>(this->u_index(k)) = this->m_problem->u_lower();
        z_upper.template segment<U>(this->u_index(k)) = this->m_problem->u_upper();
      }
      z_lower.template segment<NP>(this->p_index()) = this->m_problem->p_lower();
      z_upper.template segment<NP>(this->p_index()) = this->m_problem->p_upper();
      c_lower = VectorX::Zero(this->constraints_number());
      c_upper = VectorX::Zero(this->constraints_number());
      if (this->m_nb > 0) {
        c_lower.segment(this->boundary_row(), this->m_nb) = this->m_problem->boundary_conditions_lower();
        c_upper.segment(this->boundary_row(), this->m_nb) = this->m_problem->boundary_conditions_upper();
      }
      if (this->m_ng > 0) {
        VectorX const g_lower{this->m_problem->path_constraints_lower()};
        VectorX const g_upper{this->m_problem->path_constraints_upper()};
        Integer const gn{this->node_path_number()}, gs{this->stage_point_path_number()};
        for (Integer k{0}; k <= this->m_n; ++k) {
          c_lower.segment(this->path_row(k), gn) = g_lower(this->m_node_rows);
          c_upper.segment(this->path_row(k), gn) = g_upper(this->m_node_rows);
        }
        if (gs > 0) {
          VectorX const s_lower{this->m_problem->stage_path_constraints_lower()};
          VectorX const s_upper{this->m_problem->stage_path_constraints_upper()};
          for (Integer k{0}; k < this->m_n; ++k) {
            for (Integer i{0}; i < S; ++i) {
              c_lower.segment(this->stage_path_row(k, i), gs) = s_lower(this->m_stage_rows);
              c_upper.segment(this->stage_path_row(k, i), gs) = s_upper(this->m_stage_rows);
            }
          }
        }
      }
      if (this->m_nq > 0) {
        VectorX const q_lower{this->m_problem->state_constraints_lower()};
        VectorX const q_upper{this->m_problem->state_constraints_upper()};
        for (Integer k{0}; k <= this->m_n; ++k) {
          c_lower.segment(this->state_row(k), this->m_nq) = q_lower;
          c_upper.segment(this->state_row(k), this->m_nq) = q_upper;
        }
      }
    }

    /*\
     |  Objective
    \*/

    /**
    * Evaluate the objective function.
    * \param[in] z NLP variables.
    * \return The objective value.
    */
    Real objective(VectorX const & z) const
    {
      VectorPar const p{this->p(z)};
      Real obj{this->m_problem->parametric_mayer(this->x(z, 0), this->x(z, this->m_n), p)};
      for (Integer k{0}; k < this->m_n; ++k) {
        Real const t_k{this->m_t_mesh(k)}, h_k{this->m_t_mesh(k+1) - t_k};
        VectorF const x_k{this->x(z, k)};
        VectorU const u_k{this->u(z, k)};
        MatrixK const K_k{this->K(z, k)};
        for (Integer i{0}; i < S; ++i) {
          VectorF const x_i{x_k + K_k * this->m_tableau.A.row(i).transpose()};
          obj += h_k * this->m_tableau.b(i) * this->m_problem->parametric_lagrange(x_i, u_k, p, t_k + this->m_tableau.c(i)*h_k);
        }
      }
      return obj;
    }

    /**
    * Evaluate the gradient of the objective function.
    * \param[in] z NLP variables.
    * \return The gradient (dense).
    */
    VectorX objective_gradient(VectorX const & z) const
    {
      VectorX grad(VectorX::Zero(this->variables_number()));
      VectorPar const p{this->p(z)};
      auto const g_phi{this->m_problem->parametric_mayer_gradient(this->x(z, 0), this->x(z, this->m_n), p)};
      grad.template segment<N>(this->x_index(0))       += g_phi.template head<N>();
      grad.template segment<N>(this->x_index(this->m_n)) += g_phi.template segment<N>(N);
      grad.template segment<NP>(this->p_index())       += g_phi.template tail<NP>();
      for (Integer k{0}; k < this->m_n; ++k) {
        Real const t_k{this->m_t_mesh(k)}, h_k{this->m_t_mesh(k+1) - t_k};
        VectorF const x_k{this->x(z, k)};
        VectorU const u_k{this->u(z, k)};
        MatrixK const K_k{this->K(z, k)};
        for (Integer i{0}; i < S; ++i) {
          VectorF const x_i{x_k + K_k * this->m_tableau.A.row(i).transpose()};
          Real const w{h_k * this->m_tableau.b(i)};
          auto const g_L{this->m_problem->parametric_lagrange_gradient(x_i, u_k, p, t_k + this->m_tableau.c(i)*h_k)};
          VectorF const g_x{w * g_L.template head<N>()};
          grad.template segment<N>(this->x_index(k)) += g_x;
          for (Integer j{0}; j < S; ++j) {grad.template segment<N>(this->K_index(k, j)) += this->m_tableau.A(i, j) * g_x;}
          grad.template segment<U>(this->u_index(k)) += w * g_L.template segment<U>(N);
          grad.template segment<NP>(this->p_index()) += w * g_L.template tail<NP>();
        }
      }
      return grad;
    }

    /*\
     |  Constraints
    \*/

    /**
    * Evaluate the constraints.
    * \param[in] z NLP variables.
    * \return The constraints values.
    */
    VectorX constraints(VectorX const & z) const
    {
      VectorX c(this->constraints_number());
      auto const & sys{this->m_problem->system()};
      VectorPar const p{this->p(z)};
      for (Integer k{0}; k < this->m_n; ++k) {
        Real const t_k{this->m_t_mesh(k)}, h_k{this->m_t_mesh(k+1) - t_k};
        VectorF const x_k{this->x(z, k)};
        VectorU const u_k{this->u(z, k)};
        MatrixK const K_k{this->K(z, k)};
        for (Integer i{0}; i < S; ++i) {
          VectorF const x_i{x_k + K_k * this->m_tableau.A.row(i).transpose()};
          c.template segment<N>(this->stage_row(k, i)) =
            this->m_problem->parametric_dae(x_i, K_k.col(i)/h_k, u_k, p, t_k + this->m_tableau.c(i)*h_k);
        }
        c.template segment<N>(this->continuity_row(k)) = x_k + K_k * this->m_tableau.b - this->x(z, k+1);

        // Projection on the invariants at the end of the interval
        if constexpr (M > 0) {
          Real const t_end{this->m_t_mesh(k+1)};
          VectorF const x_end{this->x(z, k+1)};
          c.template segment<N>(this->continuity_row(k)) -= sys->Jh_x(x_end, t_end).transpose() * this->mu(z, k);
          c.template segment<M>(this->invariants_row(k)) = sys->h(x_end, t_end);
        }
      }
      if (this->m_nb > 0) {
        c.segment(this->boundary_row(), this->m_nb) =
          this->m_problem->parametric_boundary_conditions(this->x(z, 0), this->x(z, this->m_n), p);
      }
      if (this->m_ng > 0) {
        for (Integer k{0}; k <= this->m_n; ++k) {
          c.segment(this->path_row(k), this->node_path_number()) = this->m_problem->parametric_path_constraints(
            this->x(z, k), this->u(z, std::min(k, this->m_n-1)), p, this->m_t_mesh(k))(this->m_node_rows);
        }
        if (this->stage_point_path_number() > 0) {
          for (Integer k{0}; k < this->m_n; ++k) {
            Real const t_k{this->m_t_mesh(k)}, h_k{this->m_t_mesh(k+1) - t_k};
            VectorF const x_k{this->x(z, k)};
            VectorU const u_k{this->u(z, k)};
            MatrixK const K_k{this->K(z, k)};
            for (Integer i{0}; i < S; ++i) {
              VectorF const x_i{x_k + K_k * this->m_tableau.A.row(i).transpose()};
              c.segment(this->stage_path_row(k, i), this->stage_point_path_number()) =
                this->m_problem->parametric_path_constraints(x_i, u_k, p, t_k + this->m_tableau.c(i)*h_k)(this->m_stage_rows);
            }
          }
        }
      }
      if (this->m_nq > 0) {
        for (Integer k{0}; k <= this->m_n; ++k) {
          c.segment(this->state_row(k), this->m_nq) = this->m_problem->parametric_state_constraints(this->x(z, k), p, this->m_t_mesh(k));
        }
      }
      return c;
    }

    /**
    * Evaluate the nonzeros of the constraints Jacobian, in the order given by jacobian_rows() and
    * jacobian_cols().
    * \param[in] z NLP variables.
    * \return The Jacobian nonzeros.
    */
    VectorX jacobian_values(VectorX const & z) const
    {
      std::vector<Integer> rows, cols;
      std::vector<Real> vals;
      this->template jacobian_traversal<true>(&z, rows, cols, vals);
      return Eigen::Map<VectorX>(vals.data(), vals.size());
    }

    /**
    * Evaluate the constraints Jacobian as a dense matrix (for testing and debugging).
    * \param[in] z NLP variables.
    * \return The dense Jacobian.
    */
    MatrixX jacobian_dense(VectorX const & z) const
    {
      MatrixX J(MatrixX::Zero(this->constraints_number(), this->variables_number()));
      VectorX const v{this->jacobian_values(z)};
      for (Integer e{0}; e < this->jacobian_nnz(); ++e) {J(this->m_jac_rows[e], this->m_jac_cols[e]) += v(e);}
      return J;
    }

    /*\
     |  Hessian of the Lagrangian
    \*/

    /**
    * Evaluate the nonzeros of the lower triangle of the Hessian of the Lagrangian \f$ \sigma f(
    * \mathbf{z}) + \boldsymbol{\lambda}^\top\mathbf{c}(\mathbf{z}) \f$, in the order given by
    * hessian_rows() and hessian_cols().
    * \param[in] z NLP variables.
    * \param[in] sigma Objective factor \f$ \sigma \f$.
    * \param[in] lambda Constraints multipliers \f$ \boldsymbol{\lambda} \f$.
    * \return The Hessian nonzeros.
    */
    VectorX hessian_values(VectorX const & z, Real const sigma, VectorX const & lambda) const
    {
      VectorX values(VectorX::Zero(this->hessian_nnz()));

      // Block of each interval (variables x_k, K_k, u_k): the blocks are disjoint and stored one after
      // the other, with the same entries (see build_hessian_structure()). The rows of the parameters
      // in the Hessian of an interval go to its border, stored likewise after all the blocks, and to
      // the block of the parameters, the sum over the intervals.
      VectorPar const p{this->p(z)};
      Integer const block_nnz{static_cast<Integer>(this->m_interval_entries.size())};
      Integer const border_nnz{static_cast<Integer>(this->m_border_entries.size())};
      Eigen::Matrix<Real, NP, NP> H_pp(Eigen::Matrix<Real, NP, NP>::Zero());
      for (Integer k{0}; k < this->m_n; ++k) {
        MatrixE const H{this->interval_hessian(z, k, sigma, lambda)};
        Integer const base{k*block_nnz};
        for (IntervalEntry const & e : this->m_interval_entries) {values(base + e.offset) += H(e.row, e.col);}
        if constexpr (NP > 0) {
          Integer const border{this->m_border_start + k*border_nnz};
          for (IntervalEntry const & e : this->m_border_entries) {values(border + e.offset) += H(D + e.row, e.col);}
          H_pp += H.template bottomRightCorner<NP, NP>();
        }
      }
      if constexpr (NP > 0) {this->accumulate(this->p_indices(), H_pp, values);}

      // Path constraints at the last node (variables x_n, u_{n-1}, p)
      if (this->node_path_number() > 0) {
        Integer const n{this->m_n};
        VectorX const lambda_g{this->path_multipliers(lambda, this->path_row(n), this->m_node_rows)};
        this->accumulate(this->path_indices(n), this->m_problem->parametric_path_constraints_hessian(
          this->x(z, n), this->u(z, n-1), p, this->m_t_mesh(n), lambda_g), values);
      }

      // Pure state constraints at the last node (variables x_n, p)
      if (this->m_nq > 0) {
        Integer const n{this->m_n};
        VectorX const lambda_q{lambda.segment(this->state_row(n), this->m_nq)};
        this->accumulate(this->state_indices(n), this->m_problem->parametric_state_constraints_hessian(
          this->x(z, n), p, this->m_t_mesh(n), lambda_q), values);
      }

      // Projection on the invariants (variables x_{k+1}, mu_{k+1})
      if constexpr (M > 0) {
        for (Integer k{0}; k < this->m_n; ++k) {
          this->accumulate(this->projection_indices(k), this->projection_hessian(z, k, lambda), values);
        }
      }

      // Mayer term and boundary conditions (variables x_0, x_n, p)
      VectorF const x_0{this->x(z, 0)};
      VectorF const x_n{this->x(z, this->m_n)};
      MatrixBP boundary_hessian(sigma * this->m_problem->parametric_mayer_hessian(x_0, x_n, p));
      if (this->m_nb > 0) {
        VectorX const lambda_b{lambda.segment(this->boundary_row(), this->m_nb)};
        boundary_hessian += this->m_problem->parametric_boundary_conditions_hessian(x_0, x_n, p, lambda_b);
      }
      this->accumulate(this->boundary_indices(), boundary_hessian, values);

      return values;
    }

    /**
    * Evaluate the Hessian of the Lagrangian as a dense symmetric matrix (for testing and debugging).
    * \param[in] z NLP variables.
    * \param[in] sigma Objective factor \f$ \sigma \f$.
    * \param[in] lambda Constraints multipliers \f$ \boldsymbol{\lambda} \f$.
    * \return The dense Hessian.
    */
    MatrixX hessian_dense(VectorX const & z, Real const sigma, VectorX const & lambda) const
    {
      MatrixX H(MatrixX::Zero(this->variables_number(), this->variables_number()));
      VectorX const v{this->hessian_values(z, sigma, lambda)};
      for (Integer e{0}; e < this->hessian_nnz(); ++e) {
        H(this->m_hess_rows[e], this->m_hess_cols[e]) += v(e);
        if (this->m_hess_rows[e] != this->m_hess_cols[e]) {H(this->m_hess_cols[e], this->m_hess_rows[e]) += v(e);}
      }
      return H;
    }

    /*\
     |  Multipliers of the continuous problem
    \*/

    /**
    * \brief The multipliers of the NLP read as those of the optimal control problem.
    *
    * The NLP multipliers \f$ \boldsymbol{\lambda} \f$ are those of the Lagrangian \f$ f(\mathbf{z}) +
    * \boldsymbol{\lambda}^\top\mathbf{c}(\mathbf{z}) \f$ (IPOPT's convention, see
    * Sandals::IpoptResult). A constraint imposed at the points of the mesh enters the Lagrangian of
    * the continuous problem in one of two ways, which set how its multipliers are read.
    * - <b>Densities</b>: a constraint imposed in every interval, at the stage points, is the
    *   quadrature of an integral term \f$ \int \boldsymbol{\mu}(t)^\top\mathbf{c}(t)\,\mathrm{d}t
    *   \approx \sum_{k,i} h_k b_i\,\boldsymbol{\mu}(t_{k,i})^\top\mathbf{c}(t_{k,i}) \f$, with \f$
    *   t_{k,i} = t_k + c_i h_k \f$. Its NLP multiplier is \f$ \boldsymbol{\lambda}_{k,i} = h_k b_i
    *   \boldsymbol{\mu}(t_{k,i}) \f$, which vanishes as the mesh is refined: divided by the quadrature
    *   weight \f$ h_k b_i \f$, it approximates the density \f$ \boldsymbol{\mu} \f$ independently of
    *   the mesh. These are the dynamics (stage equations) and the mixed path constraints.
    * - <b>Masses</b>: a pure state constraint is paired with a measure, \f$ \int
    *   \mathbf{q}^\top\mathrm{d}\boldsymbol{\eta} \f$, which for a constraint of order one or more is
    *   concentrated at the junction and contact points (Dirac deltas, where the costate jumps).
    *   Imposed at the nodes, its NLP multiplier \f$ \boldsymbol{\eta}_k \f$ is the mass of the measure
    *   at (or around) \f$ t_k \f$, and is not divided by the step: the masses of the few nodes around
    *   a junction add up to the jump of the measure, whatever the mesh, while dividing them by \f$ h
    *   \f$ would make them grow without bound as the mesh is refined.
    *
    * The constraints at a finite number of points (the continuity conditions, the boundary
    * conditions and the projection on the invariants) are neither: their multipliers are values, and
    * are returned as they are (the continuity ones as the costate).
    *
    * <b>Costate.</b> For an explicit ODE written as \f$ \mathbf{F} = \mathbf{x}^{\prime} -
    * \mathbf{f}(\mathbf{x}, \mathbf{u}, t) \f$, the costate \f$ \mathbf{p} \f$ of the Hamiltonian \f$ H =
    * L + \mathbf{p}^\top\mathbf{f} \f$, with \f$ \mathbf{p}^{\prime} = -\nabla_{\mathbf{x}}H \f$, is
    * - \f$ \mathbf{p}(t_{k+1}^-) \approx \boldsymbol{\nu}_k \f$, the multiplier of the continuity
    *   condition \f$ \mathbf{x}_k + \sum_i b_i\mathbf{K}_{k,i} - \mathbf{x}_{k+1} = \mathbf{0} \f$ of
    *   the \f$ k \f$-th interval, which ends at \f$ t_{k+1} \f$. The stationarity of the Lagrangian in
    *   \f$ \mathbf{x}_{k+1} \f$ gives \f$ \boldsymbol{\nu}_{k+1} = \boldsymbol{\nu}_k -
    *   \mathbf{Jq}_{\mathbf{x}}^\top\boldsymbol{\eta}_{k+1} - \sum_i h b_i\nabla_{\mathbf{x}}H(t_{k+1,i})
    *   \f$ (plus the bounds on the states and the path constraints at the node, if any): the jump of the masses at the node
    *   followed by a Runge-Kutta step of the adjoint equation. So \f$ \boldsymbol{\nu}_k \f$ is the
    *   costate before (left of) the masses at \f$ t_{k+1} \f$, and the costate after them is \f$
    *   \mathbf{p}(t_k^+) = \mathbf{p}(t_k^-) - \mathbf{Jq}_{\mathbf{x}}^\top\boldsymbol{\eta}_k -
    *   \mathbf{Jg}_{\mathbf{x}}^\top\boldsymbol{\lambda}_{g,k} - \boldsymbol{\beta}_k \f$ (see
    *   Multipliers::costate_right), with \f$ \boldsymbol{\beta}_k \f$ the masses of the bounds on the
    *   states (below).
    * - \f$ \mathbf{p}(t_{k,i}) \approx -\boldsymbol{\mu}(t_{k,i}) \f$, minus the density of the
    *   dynamics: the stationarity in \f$ \mathbf{K}_{k,j} \f$ gives \f$ \boldsymbol{\mu}_{k,j} +
    *   \boldsymbol{\nu}_k = O(h_k) \f$ (exactly zero at the last stage of a stiffly accurate method,
    *   where \f$ c_S = 1 \f$, if \f$ \nabla_{\mathbf{x}}H \f$ is constant over the interval). For an
    *   implicit DAE the relation reads \f$ \mathbf{p} \approx -\mathbf{JF}_{\mathbf{x}^{\prime}}^\top
    *   \boldsymbol{\mu} \f$.
    * - \f$ \mathbf{p}(t_0^-) = -\nabla_{\mathbf{x}_0}(\phi + \boldsymbol{\lambda}_b^\top\mathbf{b}) \f$,
    *   the transversality condition, which needs the gradients at the solution (see the overload of
    *   multipliers() with the variables).
    *
    * <b>Costate with invariants.</b> On the invariants manifold the costate is defined up to its
    * components normal to the manifold, i.e., in the range of \f$ \mathbf{Jh}_{\mathbf{x}}^\top \f$:
    * only its tangent components \f$ \mathbf{P}_k\mathbf{p} \f$, with \f$ \mathbf{P}_k \f$ the
    * orthogonal projector onto \f$ \ker\mathbf{Jh}_{\mathbf{x}}(\mathbf{x}_k, t_k) \f$, are
    * comparable with those of another formulation (e.g., the reduced coordinates \f$ \boldsymbol{\xi} \f$
    * of a parametrization \f$ \mathbf{x} = \boldsymbol{\chi}(\boldsymbol{\xi}, t) \f$ of the manifold
    * have the costate \f$ \partial_{\boldsymbol{\xi}}\boldsymbol{\chi}^\top\mathbf{p} \f$). The
    * continuity multiplier still gives the left limit, \f$ \mathbf{p}(t_{k+1}^-) \approx
    * \boldsymbol{\nu}_k \f$, and the projection makes it tangent, \f$ \mathbf{Jh}_{\mathbf{x}}(
    * \mathbf{x}_{k+1}, t_{k+1})\,\boldsymbol{\nu}_k = \mathbf{0} \f$ exactly, so no correction is
    * needed. The right limit instead, the costate propagated backward by the next interval, has a
    * normal component, and the stationarity in \f$ \mathbf{x}_{k+1} \f$ becomes
    * \f[
    *   \mathbf{p}(t_{k+1}^+) = (\mathbf{I} + \mathbf{S}_{k+1})\,\mathbf{p}(t_{k+1}^-) -
    *   \mathbf{Jq}_{\mathbf{x}}^\top\boldsymbol{\eta}_{k+1} - \boldsymbol{\beta}_{k+1} -
    *   \mathbf{Jg}_{\mathbf{x}}^\top\boldsymbol{\lambda}_{g,k+1} -
    *   \mathbf{Jh}_{\mathbf{x}}^\top\boldsymbol{\lambda}_{h,k} \text{,} \qquad \mathbf{S}_{k+1} = \partial_{\mathbf{x}}^2(\boldsymbol{\mu}_k^\top\mathbf{h})
    *   (\mathbf{x}_{k+1}, t_{k+1}) \text{,}
    * \f]
    * with \f$ \boldsymbol{\lambda}_{h,k} \f$ the multipliers of the invariants rows and \f$
    * \boldsymbol{\mu}_k \f$ the projection variables mu(z, k) (so \f$ \mathbf{S}_{k+1} = O(h^{p+1})
    * \f$).
    * Projected on the tangent space, the masses jump the costate by their tangential part only, \f$
    * \mathbf{P}(\mathbf{p}^+ - \mathbf{p}^-) = -\mathbf{P}\mathbf{Jq}_{\mathbf{x}}^\top\boldsymbol{\eta} +
    * O(h^{p+1}) \f$, while their normal part is absorbed by the multipliers of the invariants, \f$
    * \boldsymbol{\lambda}_{h,k} = -(\mathbf{Jh}_{\mathbf{x}}\mathbf{Jh}_{\mathbf{x}}^\top)^{-1}
    * \mathbf{Jh}_{\mathbf{x}}(\mathbf{Jq}_{\mathbf{x}}^\top\boldsymbol{\eta}_{k+1} + \mathbf{p}(t_{k+1}^+)
    * - \mathbf{S}_{k+1}\mathbf{p}(t_{k+1}^-)) \f$, which is \f$ O(h) \f$ away from the masses. The
    * right limits are returned by the overload of multipliers() with the variables.
    *
    * <b>Bounds on the states.</b> The bounds \f$ \mathbf{x}_{\min} \leq \mathbf{x}_k \leq
    * \mathbf{x}_{\max} \f$ (Sandals::OptimalControlProblem::x_lower() and x_upper()) are imposed at
    * every node \f$ k = 0, \dots, n \f$ as bounds of the NLP variables, not as constraints: they are
    * pure state constraints with \f$ \mathbf{Jq}_{\mathbf{x}} = \mathbf{I} \f$, and their multipliers
    * are masses too. IPOPT returns them as the nonnegative \f$ \mathbf{z}_L \f$ and \f$ \mathbf{z}_U
    * \f$ of the Lagrangian \f$ f + \boldsymbol{\lambda}^\top\mathbf{c} - \mathbf{z}_L^\top(\mathbf{z} -
    * \mathbf{z}_{\min}) + \mathbf{z}_U^\top(\mathbf{z} - \mathbf{z}_{\max}) \f$, whose stationarity is
    * \f$ \nabla f + \mathbf{Jc}^\top\boldsymbol{\lambda} - \mathbf{z}_L + \mathbf{z}_U = \mathbf{0} \f$.
    * The bound terms are those of a constraint \f$ \mathbf{q}(\mathbf{x}_k) = \mathbf{x}_k \f$ with
    * the multiplier \f$ \boldsymbol{\beta}_k = \mathbf{z}_{U,k} - \mathbf{z}_{L,k} \f$ in the
    * convention of \f$ \boldsymbol{\lambda} \f$ (up to constants): positive at an active upper bound,
    * negative at an active lower bound, as the multiplier \f$ \boldsymbol{\eta}_k \f$ of the same
    * bound written as a \f$ \mathbf{q} \f$. So \f$ \boldsymbol{\beta}_k \f$ enters the stationarity
    * in \f$ \mathbf{x}_k \f$, and the jump of the costate, exactly as \f$
    * \mathbf{Jq}_{\mathbf{x}}^\top\boldsymbol{\eta}_k \f$ (see Multipliers::bounds and the overloads
    * of multipliers() with the bound multipliers). The other variables with bounds are the controls
    * \f$ \mathbf{u}_k \f$ (Sandals::OptimalControlProblem::u_lower() and u_upper()): a bound on the
    * controls is a mixed constraint, whose multiplier is a density, and the one of the
    * piecewise-constant \f$ \mathbf{u}_k \f$ is its integral over the interval; it does not enter the
    * costate (the controls do not appear in the stationarity in the states) and is not returned. The
    * stage variables \f$ \mathbf{K}_k \f$ and the projection variables \f$ \boldsymbol{\mu}_k \f$ have
    * no bounds.
    *
    * These approximations converge with the order of the discrete adjoint scheme, which for the
    * collocation methods (with \f$ \sum_i b_i a_{ij} = b_j(1 - c_j) \f$) is the order of the method
    * on the smooth arcs (Hager, 2000).
    *
    * <b>Static parameters.</b> The stationarity of the Lagrangian in the parameters \f$ \mathbf{p}
    * \f$, written with the multipliers as returned here, is the quadrature of the one of the
    * continuous problem (Huber, Gerdts and Bertolazzi, 2018): the densities enter with the weights
    * \f$ h_k b_i \f$, the masses and the values as they are,
    * \f[
    *   \partial_{\mathbf{p}}(\phi + \boldsymbol{\nu}^\top\mathbf{b}) + \sum_{k,i} h_k b_i \left(
    *   \partial_{\mathbf{p}}L + \partial_{\mathbf{p}}\mathbf{F}^\top\boldsymbol{\mu} +
    *   \partial_{\mathbf{p}}\mathbf{g}^\top\boldsymbol{\mu}_g \right)_{k,i} + \sum_k \left(
    *   \partial_{\mathbf{p}}\mathbf{q}^\top\boldsymbol{\eta}_k + \partial_{\mathbf{p}}\mathbf{g}^\top
    *   \boldsymbol{\lambda}_{g,k} \right) + \boldsymbol{\pi} = \mathbf{0} \text{,}
    * \f]
    * with \f$ \boldsymbol{\nu} \f$ the multipliers of the boundary conditions (Multipliers::boundary),
    * \f$ \boldsymbol{\mu} \f$ and \f$ \boldsymbol{\mu}_g \f$ the densities of the dynamics and of the
    * path constraints at the stage points (Multipliers::dynamics and path_stages), \f$
    * \boldsymbol{\eta}_k \f$ the masses of the pure state constraints (Multipliers::state), \f$
    * \boldsymbol{\lambda}_{g,k} \f$ the multipliers of the path constraints at the nodes
    * (Multipliers::path_nodes), and \f$ \boldsymbol{\pi} = \mathbf{z}_{U} - \mathbf{z}_{L} \f$ those of
    * the bounds on the parameters (Multipliers::parameters, in the convention of the bounds on the
    * states). The three scales (densities, masses, values) are consistent: no other factor of the
    * step appears.
    */
    struct Multipliers
    {
      MatrixXN dynamics;    /**< Densities of the stage equations \f$ \boldsymbol{\lambda}_{k,i}/(h_k b_i) \f$, column \f$ kS + i \f$ (\f$ N \times nS \f$). */
      MatrixXN costate;     /**< Costate at the nodes \f$ \mathbf{p}(t_k^-) \f$ from the continuity multipliers, column \f$ k \f$ (\f$ N \times (n+1) \f$; the column of \f$ t_0 \f$ is NaN unless computed from the variables). */
      MatrixX  path_stages; /**< Densities of the path constraints at the stage points \f$ \boldsymbol{\lambda}/(h_k b_i) \f$, column \f$ kS + i \f$ (\f$ n_g \times nS \f$, zero for the rows not imposed there). */
      MatrixX  path_nodes;  /**< Multipliers of the path constraints at the nodes, as they are, column \f$ k \f$ (\f$ n_g \times (n+1) \f$, zero for the rows not imposed there). */
      MatrixX  state;       /**< Masses of the pure state constraints at the nodes \f$ \boldsymbol{\eta}_k \f$, not divided by the step, column \f$ k \f$ (\f$ n_q \times (n+1) \f$). */
      MatrixX  invariants;  /**< Multipliers of the invariants rows \f$ \mathbf{h}(\mathbf{x}_{k+1}) = \mathbf{0} \f$ of the projection, as they are, column \f$ k \f$ (\f$ M \times n \f$). */
      MatrixXN costate_right; /**< Costate at the nodes after the masses \f$ \mathbf{p}(t_k^+) \f$, from the stationarity in \f$ \mathbf{x}_k \f$, column \f$ k \f$ (\f$ N \times (n+1) \f$; NaN unless computed from the variables; it includes the masses of the bounds only if these are given). */
      MatrixXN bounds;      /**< Masses of the bounds on the states at the nodes \f$ \boldsymbol{\beta}_k = \mathbf{z}_{U,k} - \mathbf{z}_{L,k} \f$, not divided by the step, column \f$ k \f$ (\f$ N \times (n+1) \f$; NaN unless the bound multipliers are given). */
      VectorX  boundary;    /**< Multipliers of the boundary conditions \f$ \boldsymbol{\nu} \f$, as they are (\f$ n_b \f$). */
      VectorPar parameters; /**< Multipliers of the bounds on the parameters \f$ \boldsymbol{\pi} = \mathbf{z}_U - \mathbf{z}_L \f$, as they are (\f$ N_p \f$; NaN unless the bound multipliers are given). */
    };

    /**
    * Read the multipliers of the NLP as those of the optimal control problem (see Multipliers). The
    * costate at \f$ t_0 \f$, which depends on the gradients of the boundary terms, is left NaN.
    * \param[in] lambda The constraints multipliers, in IPOPT's convention and unscaled, as in
    * Sandals::IpoptResult (IPOPT returns the multipliers of the unscaled problem also when the NLP is
    * scaled, see enable_scaling()).
    * \return The multipliers of the optimal control problem.
    */
    Multipliers multipliers(VectorX const & lambda) const
    {
      SANDALS_ASSERT(lambda.size() == this->constraints_number(), "Sandals::Collocation::multipliers(...): wrong size.");
      Real const nan{std::numeric_limits<Real>::quiet_NaN()};
      Integer const n{this->m_n};
      Multipliers m;
      m.dynamics.resize(N, n*S);
      m.costate.resize(N, n + 1);
      m.costate.col(0).setConstant(nan);
      m.path_stages = MatrixX::Zero(this->m_ng, n*S);
      m.path_nodes.resize(this->m_ng, n + 1);
      m.state.resize(this->m_nq, n + 1);
      m.invariants.resize(M, n);
      m.costate_right.setConstant(N, n + 1, nan);
      m.bounds.setConstant(N, n + 1, nan);
      m.boundary = lambda.segment(this->boundary_row(), this->m_nb);
      m.parameters.setConstant(nan);
      for (Integer k{0}; k < n; ++k) {
        Real const h_k{this->m_t_mesh(k+1) - this->m_t_mesh(k)};
        for (Integer i{0}; i < S; ++i) {
          // Quadrature weight of the stage point (a point of zero weight carries no density)
          Real const weight{h_k * this->m_tableau.b(i)};
          Real const scale{weight != Real(0.0) ? Real(1.0)/weight : nan};
          m.dynamics.col(k*S + i) = scale * lambda.template segment<N>(this->stage_row(k, i));
          if (this->stage_point_path_number() > 0) {
            m.path_stages.col(k*S + i) = scale * this->path_multipliers(lambda, this->stage_path_row(k, i), this->m_stage_rows);
          }
        }
        m.costate.col(k+1) = lambda.template segment<N>(this->continuity_row(k));
        m.invariants.col(k) = lambda.template segment<M>(this->invariants_row(k));
      }
      for (Integer k{0}; k <= n; ++k) {
        m.path_nodes.col(k) = this->path_multipliers(lambda, this->path_row(k), this->m_node_rows);
        m.state.col(k) = lambda.segment(this->state_row(k), this->m_nq);
      }
      return m;
    }

    /**
    * Read the multipliers of the NLP as those of the optimal control problem (see Multipliers),
    * including the masses of the bounds on the states \f$ \boldsymbol{\beta}_k = \mathbf{z}_{U,k} -
    * \mathbf{z}_{L,k} \f$ (see Multipliers::bounds), and the multipliers of the bounds on the
    * parameters (see Multipliers::parameters). The costate at \f$ t_0 \f$ is left NaN.
    * \param[in] lambda The constraints multipliers (see the overload with the multipliers only).
    * \param[in] z_lower The multipliers of the lower bounds of the variables \f$ \mathbf{z}_L \geq
    * \mathbf{0} \f$, in IPOPT's convention and unscaled, as Sandals::IpoptResult::z_lower.
    * \param[in] z_upper The multipliers of the upper bounds of the variables \f$ \mathbf{z}_U \geq
    * \mathbf{0} \f$, as Sandals::IpoptResult::z_upper.
    * \return The multipliers of the optimal control problem.
    */
    Multipliers multipliers(VectorX const & lambda, VectorX const & z_lower, VectorX const & z_upper) const
    {
      Multipliers m{this->multipliers(lambda)};
      m.bounds = this->bound_masses(z_lower, z_upper);
      m.parameters = z_upper.template segment<NP>(this->p_index()) - z_lower.template segment<NP>(this->p_index());
      return m;
    }

    /**
    * Read the multipliers of the NLP as those of the optimal control problem (see Multipliers),
    * including the costate at \f$ t_0 \f$ from the transversality condition \f$ \mathbf{p}(t_0^-) =
    * -\nabla_{\mathbf{x}_0}(\phi + \boldsymbol{\lambda}_b^\top\mathbf{b}) \f$: the left limit, before
    * the masses at \f$ t_0 \f$, as at the other nodes, and the right limits \f$ \mathbf{p}(t_k^+) \f$
    * at every node, after the masses of the pure state constraints, the path constraints at the
    * node, and (with invariants) the projection,
    * \f[
    *   \mathbf{p}(t_k^+) = (\mathbf{I} + \mathbf{S}_k)\,\mathbf{p}(t_k^-) -
    *   \mathbf{Jq}_{\mathbf{x}}^\top\boldsymbol{\eta}_k - \mathbf{Jg}_{\mathbf{x}}^\top
    *   \boldsymbol{\lambda}_{g,k} - \mathbf{Jh}_{\mathbf{x}}^\top\boldsymbol{\lambda}_{h,k-1} \text{,}
    * \f]
    * with the last two terms only for \f$ k \geq 1 \f$ (see Multipliers). It is the stationarity of
    * the Lagrangian in \f$ \mathbf{x}_k \f$: for \f$ k < n \f$ it equals the costate propagated
    * backward by the \f$ k \f$-th interval, \f$ \boldsymbol{\nu}_k + \sum_i
    * (\mathbf{JF}_{\mathbf{x}}^\top\boldsymbol{\lambda}_{k,i} + h_k b_i\nabla_{\mathbf{x}}L_{k,i}) \f$,
    * and at \f$ t_n \f$ the transversality value \f$ \nabla_{\mathbf{x}_n}(\phi +
    * \boldsymbol{\lambda}_b^\top\mathbf{b}) \f$, provided that no bound on the states is active at
    * the node: the masses of the bounds \f$ \boldsymbol{\beta}_k \f$ are not known here (see the
    * overload with the bound multipliers, which subtracts them too).
    * \param[in] z The NLP variables (the solution).
    * \param[in] lambda The constraints multipliers (see the overload with the multipliers only).
    * \return The multipliers of the optimal control problem.
    */
    Multipliers multipliers(VectorX const & z, VectorX const & lambda) const
    {
      Multipliers m{this->multipliers(lambda)};
      this->costate_limits(z, lambda, m);
      return m;
    }

    /**
    * Read the multipliers of the NLP as those of the optimal control problem (see Multipliers),
    * with the costate at \f$ t_0 \f$, the masses of the bounds on the states, and the right limits of
    * the costate after all the masses at the nodes,
    * \f[
    *   \mathbf{p}(t_k^+) = (\mathbf{I} + \mathbf{S}_k)\,\mathbf{p}(t_k^-) -
    *   \mathbf{Jq}_{\mathbf{x}}^\top\boldsymbol{\eta}_k - \boldsymbol{\beta}_k -
    *   \mathbf{Jg}_{\mathbf{x}}^\top\boldsymbol{\lambda}_{g,k} -
    *   \mathbf{Jh}_{\mathbf{x}}^\top\boldsymbol{\lambda}_{h,k-1} \text{,}
    * \f]
    * the complete stationarity of the Lagrangian in \f$ \mathbf{x}_k \f$ (see the overload without
    * the bound multipliers).
    * \param[in] z The NLP variables (the solution).
    * \param[in] lambda The constraints multipliers (see the overload with the multipliers only).
    * \param[in] z_lower The multipliers of the lower bounds of the variables, as Sandals::IpoptResult::z_lower.
    * \param[in] z_upper The multipliers of the upper bounds of the variables, as Sandals::IpoptResult::z_upper.
    * \return The multipliers of the optimal control problem.
    */
    Multipliers multipliers(VectorX const & z, VectorX const & lambda, VectorX const & z_lower,
      VectorX const & z_upper) const
    {
      Multipliers m{this->multipliers(lambda, z_lower, z_upper)};
      this->costate_limits(z, lambda, m);
      return m;
    }

    /**
    * Read the multipliers of the result of a solve (e.g., a Sandals::IpoptResult, or any type with
    * the members \c z, \c lambda, \c z_lower and \c z_upper in IPOPT's convention) as those of the
    * optimal control problem, with all the terms (see the overload with the variables and the bound
    * multipliers).
    * \tparam Result The type of the result.
    * \param[in] result The result of the solve (its last iterate and multipliers).
    * \return The multipliers of the optimal control problem.
    */
    template <typename Result>
    requires requires (Result const & r) {r.z; r.lambda; r.z_lower; r.z_upper;}
    Multipliers multipliers(Result const & result) const
    {return this->multipliers(result.z, result.lambda, result.z_lower, result.z_upper);}

  private:
    /**
    * Masses of the bounds on the states at the nodes, \f$ \boldsymbol{\beta}_k = \mathbf{z}_{U,k} -
    * \mathbf{z}_{L,k} \f$ (see Multipliers): the multiplier of the bound written as the constraint
    * \f$ \mathbf{x}_k \f$, in the sign convention of the constraints multipliers.
    * \param[in] z_lower The multipliers of the lower bounds of the variables.
    * \param[in] z_upper The multipliers of the upper bounds of the variables.
    * \return The masses (\f$ N \times (n+1) \f$).
    */
    MatrixXN bound_masses(VectorX const & z_lower, VectorX const & z_upper) const
    {
      SANDALS_ASSERT(z_lower.size() == this->variables_number() && z_upper.size() == this->variables_number(),
        "Sandals::Collocation::multipliers(...): wrong size of the bound multipliers.");
      MatrixXN beta(N, this->m_n + 1);
      for (Integer k{0}; k <= this->m_n; ++k) {
        beta.col(k) = z_upper.template segment<N>(this->x_index(k)) - z_lower.template segment<N>(this->x_index(k));
      }
      return beta;
    }

    /**
    * Complete the multipliers with the costate at \f$ t_0 \f$ and the right limits of the costate at
    * the nodes (see the overloads of multipliers() with the variables). The masses of the bounds on
    * the states are subtracted only if they are known (not NaN).
    * \param[in] z The NLP variables (the solution).
    * \param[in] lambda The constraints multipliers.
    * \param[in,out] m The multipliers read from the NLP multipliers.
    */
    void costate_limits(VectorX const & z, VectorX const & lambda, Multipliers & m) const
    {
      SANDALS_ASSERT(z.size() == this->variables_number(), "Sandals::Collocation::multipliers(...): wrong size of the variables.");
      Integer const n{this->m_n};
      VectorF const x_0{this->x(z, 0)};
      VectorF const x_n{this->x(z, n)};
      VectorPar const param{this->p(z)};
      VectorF p_0{-this->m_problem->parametric_mayer_gradient(x_0, x_n, param).template head<N>()};
      if (this->m_nb > 0) {
        MatrixX const Jb{this->m_problem->parametric_boundary_conditions_jacobian(x_0, x_n, param)};
        p_0 -= Jb.leftCols(N).transpose() * lambda.segment(this->boundary_row(), this->m_nb);
      }
      m.costate.col(0) = p_0;

      // Right limits: the jumps of the masses (of the pure state constraints and of the bounds), of
      // the path constraints and of the projection
      auto const & sys{this->m_problem->system()};
      bool const with_bounds{!m.bounds.hasNaN()};
      for (Integer k{0}; k <= n; ++k) {
        Real const t_k{this->m_t_mesh(k)};
        VectorF const x_k{this->x(z, k)};
        VectorF p{m.costate.col(k)};
        if constexpr (M > 0) {
          if (k > 0) {
            p += sys->Hh_x_x(x_k, t_k, this->mu(z, k-1)) * m.costate.col(k);
            p -= sys->Jh_x(x_k, t_k).transpose() * m.invariants.col(k-1);
          }
        }
        if (this->m_nq > 0) {
          p -= this->m_problem->parametric_state_constraints_jacobian(x_k, param, t_k).leftCols(N).transpose() * m.state.col(k);
        }
        if (with_bounds) {p -= m.bounds.col(k);}
        if (this->node_path_number() > 0) {
          MatrixX const Jg{this->m_problem->parametric_path_constraints_jacobian(x_k, this->u(z, std::min(k, n-1)), param, t_k)};
          p -= Jg.leftCols(N).transpose() * m.path_nodes.col(k);
        }
        m.costate_right.col(k) = p;
      }
    }

    using MatrixW  = Eigen::Matrix<Real, 2*N+U+NP, 2*N+U+NP>; /**< Hessian in the stage arguments (x, x', u, p). */
    using MatrixPW = Eigen::Matrix<Real, 2*N+U+NP, E>;       /**< Map from the extended interval variables to the stage arguments. */
    using MatrixPL = Eigen::Matrix<Real, N+U+NP, E>;         /**< Map from the extended interval variables to the (x, u, p) arguments. */
    using MatrixPQ = Eigen::Matrix<Real, N+NP, E>;           /**< Map from the extended interval variables to the (x, p) arguments. */
    using MatrixE  = Eigen::Matrix<Real, E, E>;              /**< Hessian in the extended interval variables. */
    using MatrixBP = Eigen::Matrix<Real, 2*N+NP, 2*N+NP>;    /**< Hessian in the boundary arguments (x_0, x_n, p). */
    using SparseMap = Eigen::SparseMatrix<Real>;             /**< Sparse linear map (from the interval variables to the arguments of a point). */

    /**
    * \param[in] k Interval index. \param[in] c Index in the extended variables of the interval.
    * \return The NLP index of the variable: the variables of the interval (\f$ c < D \f$) are stored
    * contiguously from \f$ \mathbf{x}_k \f$, the parameters (\f$ c \geq D \f$) at the end.
    */
    Integer interval_index(Integer const k, Integer const c) const
    {return c < D ? this->x_index(k) + c : this->p_index() + c - D;}

    /**
    * Linear map from the extended interval variables \f$ (\mathbf{x}_k, \mathbf{K}_k, \mathbf{u}_k,
    * \mathbf{p}) \f$ to the arguments of the \f$ i \f$-th stage \f$ (\mathbf{x}_k + \sum_j a_{ij}
    * \mathbf{K}_{k,j}, \mathbf{K}_{k,i}/h_k, \mathbf{u}_k, \mathbf{p}) \f$.
    */
    MatrixPW stage_map(Integer const i, Real const h_k) const
    {
      MatrixPW P(MatrixPW::Zero());
      P.template block<N, N>(0, 0).setIdentity();
      for (Integer j{0}; j < S; ++j) {
        P.template block<N, N>(0, N + j*N) = this->m_tableau.A(i, j) * MatrixF::Identity();
      }
      P.template block<N, N>(N, N + i*N) = MatrixF::Identity() / h_k;
      P.template block<U, U>(2*N, N + N*S).setIdentity();
      P.template block<NP, NP>(2*N + U, D).setIdentity();
      return P;
    }

    /**
    * Linear map from the extended interval variables to the arguments \f$ (\mathbf{x}_k + \sum_j
    * a_{ij}\mathbf{K}_{k,j}, \mathbf{u}_k, \mathbf{p}) \f$ of the path constraints at the \f$ i \f$-th
    * stage point.
    */
    MatrixPL stage_path_map(Integer const i) const
    {
      MatrixPL Q(MatrixPL::Zero());
      Q.template block<N, N>(0, 0).setIdentity();
      for (Integer j{0}; j < S; ++j) {Q.template block<N, N>(0, N + j*N) = this->m_tableau.A(i, j) * MatrixF::Identity();}
      Q.template block<U, U>(N, N + N*S).setIdentity();
      Q.template block<NP, NP>(N + U, D).setIdentity();
      return Q;
    }

    /**
    * Linear map from the extended interval variables to the arguments \f$ (\mathbf{x}_k,
    * \mathbf{u}_k, \mathbf{p}) \f$ of the path constraints at the node \f$ t_k \f$.
    */
    static MatrixPL node_path_map()
    {
      MatrixPL R(MatrixPL::Zero());
      R.template block<N, N>(0, 0).setIdentity();
      R.template block<U, U>(N, N + N*S).setIdentity();
      R.template block<NP, NP>(N + U, D).setIdentity();
      return R;
    }

    /**
    * Linear map from the extended interval variables to the arguments \f$ (\mathbf{x}_k, \mathbf{p})
    * \f$ of the pure state constraints at the node \f$ t_k \f$.
    */
    static MatrixPQ node_state_map()
    {
      MatrixPQ R(MatrixPQ::Zero());
      R.template block<N, N>(0, 0).setIdentity();
      R.template block<NP, NP>(N, D).setIdentity();
      return R;
    }

    /**
    * Hessian of the Lagrangian restricted to the variables of the \f$ k \f$-th interval extended by
    * the parameters: stage equations, Lagrange term at the stages, path and pure state constraints at
    * the node \f$ t_k \f$, and path constraints at the stage points.
    */
    MatrixE interval_hessian(VectorX const & z, Integer const k, Real const sigma, VectorX const & lambda) const
    {
      Real const t_k{this->m_t_mesh(k)};
      Real const h_k{this->m_t_mesh(k+1) - t_k};
      VectorF const x_k{this->x(z, k)};
      VectorU const u_k{this->u(z, k)};
      MatrixK const K_k{this->K(z, k)};
      VectorPar const p{this->p(z)};

      MatrixE H(MatrixE::Zero());
      for (Integer i{0}; i < S; ++i) {
        Real const t_i{t_k + this->m_tableau.c(i)*h_k};
        VectorF const x_i{x_k + K_k * this->m_tableau.A.row(i).transpose()};
        VectorF const x_dot_i{K_k.col(i)/h_k};
        MatrixPW const P{this->stage_map(i, h_k)};
        SparseMap const P_sparse{P.sparseView()}; // the maps are mostly zero: sparse products

        // Stage equations: chain rule through the linear map P
        VectorF const lambda_i{lambda.template segment<N>(this->stage_row(k, i))};
        H += P_sparse.transpose() * MatrixX(this->m_problem->parametric_dae_hessian(x_i, x_dot_i, u_k, p, t_i, lambda_i) * P_sparse);

        // Lagrange term with quadrature weight h_k b_i (arguments x, u and p only)
        if (sigma != Real(0.0)) {
          MatrixPL Q;
          Q << P.template topRows<N>(), P.template bottomRows<U+NP>();
          SparseMap const Q_sparse{Q.sparseView()};
          Real const weight{sigma * h_k * this->m_tableau.b(i)};
          H += Q_sparse.transpose() * MatrixX(weight * this->m_problem->parametric_lagrange_hessian(x_i, u_k, p, t_i) * Q_sparse);
        }
      }

      // Path constraints at the node t_k (arguments x_k, u_k and p), and pure state constraints there
      // (arguments x_k and p)
      SparseMap const R_sparse{node_path_map().sparseView()};
      if (this->m_nq > 0) {
        SparseMap const Rx_sparse{node_state_map().sparseView()};
        VectorX const lambda_q{lambda.segment(this->state_row(k), this->m_nq)};
        H += Rx_sparse.transpose() * MatrixX(this->m_problem->parametric_state_constraints_hessian(x_k, p, t_k, lambda_q) * Rx_sparse);
      }
      if (this->m_ng > 0) {
        if (this->node_path_number() > 0) { // all zero multipliers otherwise
          VectorX const lambda_g{this->path_multipliers(lambda, this->path_row(k), this->m_node_rows)};
          H += R_sparse.transpose() * MatrixX(this->m_problem->parametric_path_constraints_hessian(x_k, u_k, p, t_k, lambda_g) * R_sparse);
        }
        if (this->stage_point_path_number() > 0) {
          for (Integer i{0}; i < S; ++i) {
            SparseMap const Q_sparse{this->stage_path_map(i).sparseView()};
            VectorF const x_i{x_k + K_k * this->m_tableau.A.row(i).transpose()};
            VectorX const lambda_gi{this->path_multipliers(lambda, this->stage_path_row(k, i), this->m_stage_rows)};
            H += Q_sparse.transpose() * MatrixX(this->m_problem->parametric_path_constraints_hessian(x_i, u_k, p, t_k + this->m_tableau.c(i)*h_k, lambda_gi) * Q_sparse);
          }
        }
      }
      return H;
    }

    /**
    * Hessian of the Lagrangian terms of the projection at the end of the \f$ k \f$-th interval, in the
    * variables \f$ (\mathbf{x}_{k+1}, \boldsymbol{\mu}_{k+1}) \f$. With the continuity multipliers \f$
    * \boldsymbol{\lambda}_c \f$ and the invariants multipliers \f$ \boldsymbol{\lambda}_h \f$, the terms
    * are \f$ -\boldsymbol{\mu}^\top\mathbf{Jh}_{\mathbf{x}}(\mathbf{x})\boldsymbol{\lambda}_c +
    * \boldsymbol{\lambda}_h^\top\mathbf{h}(\mathbf{x}) \f$, whose second derivatives are
    * - \f$ \partial^2/\partial\mathbf{x}^2 = -\mathbf{Th}_{\mathbf{x}\mathbf{x}}(\boldsymbol{\mu},
    *   \boldsymbol{\lambda}_c) + \mathbf{Hh}_{\mathbf{x}\mathbf{x}}(\boldsymbol{\lambda}_h) \f$;
    * - \f$ \partial^2/\partial\mathbf{x}\,\partial\mu_j = -\mathbf{Hh}_{\mathbf{x}\mathbf{x}}(
    *   \mathbf{e}_j)\boldsymbol{\lambda}_c \f$ (the Hessian of the \f$ j \f$-th invariant times \f$
    *   \boldsymbol{\lambda}_c \f$);
    * - \f$ \partial^2/\partial\boldsymbol{\mu}^2 = \mathbf{0} \f$.
    */
    Eigen::Matrix<Real, N+M, N+M> projection_hessian(VectorX const & z, Integer const k, VectorX const & lambda) const
    {
      auto const & sys{this->m_problem->system()};
      Real const t_end{this->m_t_mesh(k+1)};
      VectorF const x_end{this->x(z, k+1)};
      VectorF const lambda_c{lambda.template segment<N>(this->continuity_row(k))};
      VectorH const lambda_h{lambda.template segment<M>(this->invariants_row(k))};

      Eigen::Matrix<Real, N+M, N+M> H(Eigen::Matrix<Real, N+M, N+M>::Zero());
      H.template topLeftCorner<N, N>() = sys->Hh_x_x(x_end, t_end, lambda_h)
        - sys->Th_x_x(x_end, t_end, this->mu(z, k), lambda_c);
      for (Integer j{0}; j < M; ++j) {
        VectorF const column{-sys->Hh_x_x(x_end, t_end, VectorH::Unit(j)) * lambda_c};
        H.template block<N, 1>(0, N + j) = column;
        H.template block<1, N>(N + j, 0) = column.transpose();
      }
      return H;
    }

    /** \return The NLP indices of the projection variables [x_{k+1}, mu_{k+1}] of the interval k. */
    std::vector<Integer> projection_indices(Integer const k) const
    {
      std::vector<Integer> idx(N+M);
      for (Integer a{0}; a < N; ++a) {idx[a] = this->x_index(k+1) + a;}
      for (Integer a{0}; a < M; ++a) {idx[N + a] = this->mu_index(k) + a;}
      return idx;
    }

    /**
    * Traverse the constraints Jacobian in a fixed order, collecting the sparsity pattern and,
    * optionally, the values.
    */
    template <bool Values>
    void jacobian_traversal(VectorX const * z, std::vector<Integer> & rows, std::vector<Integer> & cols,
      std::vector<Real> & vals) const
    {
      auto const & sys{this->m_problem->system()};
      auto push = [&] (Integer const r, Integer const c, Real const v) {
        rows.push_back(r); cols.push_back(c);
        if constexpr (Values) {vals.push_back(v);} else {(void)v;}
      };
      VectorPar p(VectorPar::Zero());
      if constexpr (Values) {p = this->p(*z);}

      for (Integer k{0}; k < this->m_n; ++k) {
        Real const t_k{this->m_t_mesh(k)}, h_k{this->m_t_mesh(k+1) - t_k};
        VectorF x_k; VectorU u_k; MatrixK K_k;
        if constexpr (Values) {x_k = this->x(*z, k); u_k = this->u(*z, k); K_k = this->K(*z, k);}

        // Stage equations (N x E blocks on the interval variables and the parameters)
        for (Integer i{0}; i < S; ++i) {
          Eigen::Matrix<Real, N, E> B(Eigen::Matrix<Real, N, E>::Zero());
          if constexpr (Values) {
            Real const t_i{t_k + this->m_tableau.c(i)*h_k};
            VectorF const x_i{x_k + K_k * this->m_tableau.A.row(i).transpose()};
            VectorF const x_dot_i{K_k.col(i)/h_k};
            auto const JF{this->m_problem->parametric_dae_jacobian(x_i, x_dot_i, u_k, p, t_i)};
            MatrixF const JF_x{JF.template leftCols<N>()};
            B.template block<N, N>(0, 0) = JF_x;
            for (Integer j{0}; j < S; ++j) {B.template block<N, N>(0, N + j*N) = this->m_tableau.A(i, j) * JF_x;}
            B.template block<N, N>(0, N + i*N) += JF.template middleCols<N>(N) / h_k;
            B.template block<N, U>(0, N + N*S) = JF.template middleCols<U>(2*N);
            B.template block<N, NP>(0, D) = JF.template rightCols<NP>();
          }
          MatrixXb const & pattern{this->m_stage_pattern[i]};
          for (Integer r{0}; r < N; ++r) {
            for (Integer c{0}; c < E; ++c) {
              if (pattern(r, c)) {push(this->stage_row(k, i) + r, this->interval_index(k, c), B(r, c));}
            }
          }
        }

        // Continuity conditions: diagonal blocks on x_k and K_k
        for (Integer r{0}; r < N; ++r) {
          Integer const row{this->continuity_row(k) + r};
          push(row, this->x_index(k) + r, Real(1.0));
          for (Integer i{0}; i < S; ++i) {push(row, this->K_index(k, i) + r, this->m_tableau.b(i));}
        }

        // Continuity conditions on x_{k+1}: -I without invariants, otherwise the projection adds
        // -Hh_x_x(mu) on x_{k+1} and -Jh_x^T on mu_{k+1}
        if constexpr (M == 0) {
          for (Integer r{0}; r < N; ++r) {push(this->continuity_row(k) + r, this->x_index(k+1) + r, Real(-1.0));}
        } else {
          MatrixF dc_dx(-MatrixF::Identity());
          Eigen::Matrix<Real, N, M> dc_dmu(Eigen::Matrix<Real, N, M>::Zero());
          if constexpr (Values) {
            Real const t_end{this->m_t_mesh(k+1)};
            VectorF const x_end{this->x(*z, k+1)};
            dc_dx  -= sys->Hh_x_x(x_end, t_end, this->mu(*z, k));
            dc_dmu  = -sys->Jh_x(x_end, t_end).transpose();
          }
          for (Integer r{0}; r < N; ++r) {
            for (Integer c{0}; c < N; ++c) {if (this->m_cont_pattern(r, c)) {push(this->continuity_row(k) + r, this->x_index(k+1) + c, dc_dx(r, c));}}
            for (Integer c{0}; c < M; ++c) {if (this->m_inv_jpattern(c, r)) {push(this->continuity_row(k) + r, this->mu_index(k) + c, dc_dmu(r, c));}}
          }
        }
      }

      // Boundary conditions (blocks on x_0, x_n and p, within the pattern of the problem)
      if (this->m_nb > 0) {
        MatrixX Jb(MatrixX::Zero(this->m_nb, 2*N+NP));
        if constexpr (Values) {Jb = this->m_problem->parametric_boundary_conditions_jacobian(this->x(*z, 0), this->x(*z, this->m_n), p);}
        std::vector<Integer> const idx(this->boundary_indices());
        for (Integer r{0}; r < this->m_nb; ++r) {
          for (Integer c{0}; c < 2*N+NP; ++c) {if (this->m_bound_jpattern(r, c)) {push(this->boundary_row() + r, idx[c], Jb(r, c));}}
        }
      }

      // Path constraints (blocks on x_k, u_k and p)
      if (this->m_ng > 0) {
        for (Integer k{0}; k <= this->m_n; ++k) {
          MatrixX Jg(MatrixX::Zero(this->m_ng, N+U+NP));
          if constexpr (Values) {
            Jg = this->m_problem->parametric_path_constraints_jacobian(this->x(*z, k), this->u(*z, std::min(k, this->m_n-1)), p, this->m_t_mesh(k));
          }
          std::vector<Integer> const idx(this->path_indices(k));
          for (Integer q{0}; q < this->node_path_number(); ++q) {
            Integer const r{this->m_node_rows[q]};
            for (Integer c{0}; c < N+U+NP; ++c) {if (this->m_path_jpattern(r, c)) {push(this->path_row(k) + q, idx[c], Jg(r, c));}}
          }
        }
        // At the stage points (blocks on the interval variables x_k, K_k, u_k and p)
        if (this->stage_point_path_number() > 0) {
          for (Integer k{0}; k < this->m_n; ++k) {
            for (Integer i{0}; i < S; ++i) {
              MatrixX Jgi(MatrixX::Zero(this->m_ng, E));
              if constexpr (Values) {
                Real const t_k{this->m_t_mesh(k)}, h_k{this->m_t_mesh(k+1) - t_k};
                VectorF const x_i{this->x(*z, k) + this->K(*z, k) * this->m_tableau.A.row(i).transpose()};
                Jgi = this->m_problem->parametric_path_constraints_jacobian(x_i, this->u(*z, k), p, t_k + this->m_tableau.c(i)*h_k) * this->stage_path_map(i);
              }
              MatrixXb const & pattern{this->m_stage_path_pattern[i]};
              for (Integer q{0}; q < this->stage_point_path_number(); ++q) {
                Integer const r{this->m_stage_rows[q]};
                for (Integer c{0}; c < E; ++c) {if (pattern(r, c)) {push(this->stage_path_row(k, i) + q, this->interval_index(k, c), Jgi(r, c));}}
              }
            }
          }
        }
      }

      // Pure state constraints (blocks on x_k and p, within the pattern of the problem)
      if (this->m_nq > 0) {
        for (Integer k{0}; k <= this->m_n; ++k) {
          MatrixX Jq(MatrixX::Zero(this->m_nq, N+NP));
          if constexpr (Values) {Jq = this->m_problem->parametric_state_constraints_jacobian(this->x(*z, k), p, this->m_t_mesh(k));}
          std::vector<Integer> const idx(this->state_indices(k));
          for (Integer r{0}; r < this->m_nq; ++r) {
            for (Integer c{0}; c < N+NP; ++c) {if (this->m_state_jpattern(r, c)) {push(this->state_row(k) + r, idx[c], Jq(r, c));}}
          }
        }
      }

      // Invariants at the end of each interval (dense blocks on x_{k+1})
      if constexpr (M > 0) {
        for (Integer k{0}; k < this->m_n; ++k) {
          MatrixJH Jh(MatrixJH::Zero());
          if constexpr (Values) {Jh = sys->Jh_x(this->x(*z, k+1), this->m_t_mesh(k+1));}
          for (Integer r{0}; r < M; ++r) {
            for (Integer c{0}; c < N; ++c) {if (this->m_inv_jpattern(r, c)) {push(this->invariants_row(k) + r, this->x_index(k+1) + c, Jh(r, c));}}
          }
        }
      }
    }

    /**
    * Select the path constraints imposed at the nodes and at the stage points: those whose bounds
    * there are not both infinite. A mixed constraint, which contains the controls or the algebraic
    * states, is meant for the stage points only, where the controls of the interval and the stage
    * values meet; a pure state constraint is meant for the nodes (see
    * Sandals::OptimalControlProblem::stage_path_constraints_lower()). The stage points are used
    * only when enabled, and the nodes can be left out (see enable_stage_path()).
    */
    void select_path_rows()
    {
      auto const finite = [] (VectorX const & lower, VectorX const & upper) {
        std::vector<Integer> rows;
        for (Integer r{0}; r < lower.size(); ++r) {
          if (std::isfinite(lower(r)) || std::isfinite(upper(r))) {rows.push_back(r);}
        }
        return rows;
      };
      this->m_node_rows.clear();
      this->m_stage_rows.clear();
      if (this->m_ng == 0) {return;}
      if (this->m_node_path) {
        this->m_node_rows = finite(this->m_problem->path_constraints_lower(), this->m_problem->path_constraints_upper());
      }
      if (this->m_stage_path) {
        this->m_stage_rows = finite(this->m_problem->stage_path_constraints_lower(), this->m_problem->stage_path_constraints_upper());
      }
    }

    /**
    * Expand the multipliers of the path constraints imposed at a node or at a stage point to all the
    * path constraints of the problem (zero for those not imposed there).
    * \param[in] lambda The multipliers of the NLP constraints.
    * \param[in] row The first row of the path constraints at the point.
    * \param[in] rows The path constraints imposed at the point.
    * \return The multipliers of the path constraints of the problem (size \f$ n_g \f$).
    */
    VectorX path_multipliers(VectorX const & lambda, Integer const row, std::vector<Integer> const & rows) const
    {
      VectorX lambda_g(VectorX::Zero(this->m_ng));
      lambda_g(rows) = lambda.segment(row, static_cast<Integer>(rows.size()));
      return lambda_g;
    }

    /**
    * Build the structural patterns of the blocks from those of the problem: the stage blocks of the
    * Jacobian (the stage arguments are x_k + sum_j a_ij K_j, K_i/h, u_k and p), the Hessian of an
    * interval in its variables extended by the parameters (the stage Hessians, the Lagrange term, and
    * the path and pure state constraints at the node, through the same linear maps), and the path,
    * state, invariants and projection blocks.
    */
    void build_patterns()
    {
      if (!this->m_sparsity) { // dense blocks
        for (Integer i{0}; i < S; ++i) {this->m_stage_pattern[i] = MatrixXb::Constant(N, E, true);}
        this->m_interval_pattern = MatrixXb::Constant(E, E, true);
        this->m_path_jpattern = MatrixXb::Constant(this->m_ng, N+U+NP, true);
        this->m_path_hpattern = MatrixXb::Constant(N+U+NP, N+U+NP, true);
        for (Integer i{0}; i < S; ++i) {this->m_stage_path_pattern[i] = MatrixXb::Constant(this->m_ng, E, true);}
        this->m_state_jpattern = MatrixXb::Constant(this->m_nq, N+NP, true);
        this->m_state_hpattern = MatrixXb::Constant(N+NP, N+NP, true);
        this->m_inv_jpattern = MatrixXb::Constant(M, N, true);
        this->m_cont_pattern = MatrixXb::Constant(N, N, true);
        this->m_bound_jpattern = MatrixXb::Constant(this->m_nb, 2*N+NP, true);
        this->m_bound_hpattern = MatrixXb::Constant(2*N+NP, 2*N+NP, true);
        return;
      }
      using MatrixXd = Eigen::Matrix<Real, Eigen::Dynamic, Eigen::Dynamic>;
      auto const to01 = [] (MatrixXb const & P) {return P.template cast<Real>().eval();};
      auto const nonzero = [] (auto const & P) {return MatrixXd((P.array() != Real(0.0)).template cast<Real>());};
      MatrixXd const JF{to01(this->m_problem->dae_jacobian_pattern())};
      MatrixXd const HF{to01(this->m_problem->dae_hessian_pattern())};
      MatrixXd const HL{to01(this->m_problem->lagrange_hessian_pattern())};
      SANDALS_ASSERT(JF.cols() == 2*N+U+NP && HF.cols() == 2*N+U+NP && HL.cols() == N+U+NP,
        "Sandals::Collocation::build_patterns(): the patterns of the problem must be in the arguments extended by the parameters.");
      MatrixXd Hinterval(MatrixXd::Zero(E, E));
      for (Integer i{0}; i < S; ++i) {
        MatrixXd const P{nonzero(this->stage_map(i, Real(1.0)))};
        this->m_stage_pattern[i] = ((JF * P).array() != Real(0.0));
        Hinterval += P.transpose() * HF * P;
        MatrixXd Q(N+U+NP, E);
        Q << P.topRows(N), P.bottomRows(U+NP);
        Hinterval += Q.transpose() * HL * Q;
      }
      this->m_path_jpattern = this->m_problem->path_jacobian_pattern();
      this->m_path_hpattern = this->m_problem->path_hessian_pattern();
      this->m_bound_jpattern = this->m_problem->boundary_jacobian_pattern();
      this->m_bound_hpattern = this->m_problem->boundary_hessian_pattern();
      if (this->m_ng > 0) {
        MatrixXd const R{nonzero(node_path_map())};
        Hinterval += R.transpose() * to01(this->m_path_hpattern) * R;
        for (Integer i{0}; i < S; ++i) {
          MatrixXd const Q{nonzero(this->stage_path_map(i))};
          this->m_stage_path_pattern[i] = ((to01(this->m_path_jpattern) * Q).array() != Real(0.0));
          if (this->stage_point_path_number() > 0) {Hinterval += Q.transpose() * to01(this->m_path_hpattern) * Q;}
        }
      }
      this->m_state_jpattern = this->m_problem->state_jacobian_pattern();
      this->m_state_hpattern = this->m_problem->state_hessian_pattern();
      if (this->m_nq > 0) { // on x_k and p
        MatrixXd const R{nonzero(node_state_map())};
        Hinterval += R.transpose() * to01(this->m_state_hpattern) * R;
      }
      this->m_interval_pattern = (Hinterval.array() != Real(0.0));
      this->m_inv_jpattern = this->m_problem->invariants_jacobian_pattern();
      MatrixXb identity(MatrixXb::Constant(N, N, false));
      for (Integer a{0}; a < N; ++a) {identity(a, a) = true;}
      this->m_cont_pattern = identity.array() || this->m_problem->invariants_hessian_pattern().array();
      SANDALS_ASSERT((this->m_ng == 0 || this->m_path_jpattern.cols() == N+U+NP) &&
        (this->m_nq == 0 || this->m_state_jpattern.cols() == N+NP) && (this->m_nb == 0 || this->m_bound_jpattern.cols() == 2*N+NP),
        "Sandals::Collocation::build_patterns(): the patterns of the problem must be in the arguments extended by the parameters.");
    }

    /** Build the Jacobian sparsity pattern. */
    void build_jacobian_structure()
    {
      std::vector<Real> dummy;
      this->m_jac_rows.clear();
      this->m_jac_cols.clear();
      this->template jacobian_traversal<false>(nullptr, this->m_jac_rows, this->m_jac_cols, dummy);
    }

    /** \return The NLP indices of the path constraints arguments [x_k, u_k, p] at node k. */
    std::vector<Integer> path_indices(Integer const k) const
    {
      std::vector<Integer> idx(N+U+NP);
      for (Integer a{0}; a < N; ++a) {idx[a] = this->x_index(k) + a;}
      for (Integer a{0}; a < U; ++a) {idx[N + a] = this->u_index(std::min(k, this->m_n-1)) + a;}
      for (Integer a{0}; a < NP; ++a) {idx[N + U + a] = this->p_index() + a;}
      return idx;
    }

    /** \return The NLP indices of the pure state constraints arguments [x_k, p] at node k. */
    std::vector<Integer> state_indices(Integer const k) const
    {
      std::vector<Integer> idx(N+NP);
      for (Integer a{0}; a < N; ++a) {idx[a] = this->x_index(k) + a;}
      for (Integer a{0}; a < NP; ++a) {idx[N + a] = this->p_index() + a;}
      return idx;
    }

    /** \return The NLP indices of the boundary arguments [x_0, x_n, p]. */
    std::vector<Integer> boundary_indices() const
    {
      std::vector<Integer> idx(2*N+NP);
      for (Integer a{0}; a < N; ++a) {idx[a] = this->x_index(0) + a; idx[N + a] = this->x_index(this->m_n) + a;}
      for (Integer a{0}; a < NP; ++a) {idx[2*N + a] = this->p_index() + a;}
      return idx;
    }

    /** \return The NLP indices of the parameters p. */
    std::vector<Integer> p_indices() const
    {
      std::vector<Integer> idx(NP);
      for (Integer a{0}; a < NP; ++a) {idx[a] = this->p_index() + a;}
      return idx;
    }

    /** Add the lower triangle of a dense block over the given (distinct) indices to the pattern. */
    void add_hessian_block(std::vector<Integer> const & idx, MatrixXb const * pattern = nullptr)
    {
      Integer const size{static_cast<Integer>(idx.size())};
      for (Integer ia{0}; ia < size; ++ia) {
        for (Integer ib{0}; ib < size; ++ib) {
          Integer const a{idx[ia]}, b{idx[ib]};
          if (a < b || (pattern != nullptr && !(*pattern)(ia, ib))) {continue;}
          Index const key{a, b};
          if (this->m_hess_map.find(key) == this->m_hess_map.end()) {
            this->m_hess_map.emplace(key, static_cast<Integer>(this->m_hess_rows.size()));
            this->m_hess_rows.push_back(a);
            this->m_hess_cols.push_back(b);
          }
        }
      }
    }

    /** Build the Hessian sparsity pattern (lower triangle, duplicates merged). */
    void build_hessian_structure()
    {
      this->m_hess_rows.clear();
      this->m_hess_cols.clear();
      this->m_hess_map.clear();
      std::vector<Integer> idx(D);
      for (Integer k{0}; k < this->m_n; ++k) {
        for (Integer a{0}; a < D; ++a) {idx[a] = this->x_index(k) + a;}
        this->add_hessian_block(idx, &this->m_interval_pattern);
      }
      // The interval blocks come first, one after the other, with the same local entries: record them
      // once (from the first block), so that the assembly needs no search
      this->m_interval_entries.clear();
      Integer const block_nnz{this->m_n > 0 ? static_cast<Integer>(this->m_hess_rows.size())/this->m_n : 0};
      SANDALS_ASSERT(block_nnz*this->m_n == static_cast<Integer>(this->m_hess_rows.size()),
        "Sandals::Collocation::build_hessian_structure(): the interval blocks are not uniform.");
      for (Integer e{0}; e < block_nnz; ++e) {
        this->m_interval_entries.push_back({this->m_hess_rows[e] - this->x_index(0), this->m_hess_cols[e] - this->x_index(0), e});
      }

      // The border of each interval, the rows of the parameters against its variables (in the lower
      // triangle, since the parameters come last), follows: uniform blocks as well, recorded once.
      // Then the block of the parameters, and the blocks of the last node and of the boundary, with
      // their entries on the parameters (merged with those already present).
      this->m_border_entries.clear();
      this->m_border_start = static_cast<Integer>(this->m_hess_rows.size());
      if constexpr (NP > 0) {
        for (Integer k{0}; k < this->m_n; ++k) {
          for (Integer a{0}; a < NP; ++a) {
            for (Integer c{0}; c < D; ++c) {
              if (!this->m_interval_pattern(D + a, c)) {continue;}
              Index const key{this->p_index() + a, this->x_index(k) + c};
              Integer const offset{static_cast<Integer>(this->m_hess_rows.size())};
              this->m_hess_map.emplace(key, offset);
              this->m_hess_rows.push_back(key.first);
              this->m_hess_cols.push_back(key.second);
              if (k == 0) {this->m_border_entries.push_back({a, c, offset - this->m_border_start});}
            }
          }
        }
        MatrixXb const pp_pattern{this->m_interval_pattern.bottomRightCorner(NP, NP)};
        this->add_hessian_block(this->p_indices(), &pp_pattern);
      }
      if (this->m_ng > 0) {this->add_hessian_block(this->path_indices(this->m_n), &this->m_path_hpattern);}
      if (this->m_nq > 0) {this->add_hessian_block(this->state_indices(this->m_n), &this->m_state_hpattern);}
      if constexpr (M > 0) {
        for (Integer k{0}; k < this->m_n; ++k) {this->add_hessian_block(this->projection_indices(k));}
      }
      this->add_hessian_block(this->boundary_indices(), &this->m_bound_hpattern);
    }

    /** Accumulate the lower triangle of a dense symmetric block over the given indices. */
    template <typename Matrix>
    void accumulate(std::vector<Integer> const & idx, Matrix const & H, VectorX & vals) const
    {
      Integer const size{static_cast<Integer>(idx.size())};
      for (Integer a{0}; a < size; ++a) {
        for (Integer b{0}; b < size; ++b) {
          if (idx[a] < idx[b]) {continue;}
          auto const it{this->m_hess_map.find(Index{idx[a], idx[b]})};
          if (it != this->m_hess_map.end()) {vals(it->second) += H(a, b);} // structurally zero otherwise
        }
      }
    }

  }; // class Collocation

} // namespace Sandals

#endif // SANDALS_COLLOCATION_HH
