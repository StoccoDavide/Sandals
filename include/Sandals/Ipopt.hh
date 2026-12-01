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

#ifndef SANDALS_IPOPT_HH
#define SANDALS_IPOPT_HH

// This header is optional and requires IPOPT (https://coin-or.github.io/Ipopt) to be available.
#include <algorithm>
#include <limits>
#include <type_traits>
#include <utility>

#include <IpIpoptApplication.hpp>
#include <IpTNLP.hpp>

#include <Sandals/Collocation.hh>
#include <Sandals/MultipleShooting.hh>

namespace Sandals
{

  /*\
   |   ___                  _
   |  |_ _|_ __   ___  _ __ | |_
   |   | || '_ \ / _ \| '_ \| __|
   |   | || |_) | (_) | |_) | |_
   |  |___| .__/ \___/| .__/ \__|
   |      |_|         |_|
  \*/

  /**
  * \brief Progress of one IPOPT iteration.
  */
  struct IpoptIteration
  {
    Integer iteration;            /**< Iteration number. */
    double  objective;            /**< Objective value. */
    double  primal_infeasibility; /**< Constraints violation (unscaled). */
    double  dual_infeasibility;   /**< Optimality error (scaled). */
    double  barrier;              /**< Barrier parameter. */
    bool    restoration;          /**< True during the feasibility restoration phase. */
  };

  /** True if the NLP provides structural scaling factors, scaled() and scaling(z_scale, c_scale). */
  template <typename NLP, typename = void>
  struct HasScaling : std::false_type {};

  template <typename NLP>
  struct HasScaling<NLP, std::void_t<decltype(std::declval<NLP const &>().scaled())>> : std::true_type {};

  /** Largest gradient entry of a row or of the objective of a scaled NLP (as IPOPT's nlp_scaling_max_gradient). */
  inline constexpr double MAX_GRADIENT{100.0};

  /** Smallest scaling factor of a row or of the objective of a scaled NLP (as IPOPT's nlp_scaling_min_value). */
  inline constexpr double MIN_SCALING{1.0e-8};

  /**
  * Scaling factor of a row (or of the objective) from the largest entry of its gradient, as IPOPT's
  * gradient-based scaling: rows are only scaled down, to a largest gradient entry of MAX_GRADIENT,
  * by a factor of at least MIN_SCALING. A row whose gradient is small is not scaled up, since its
  * scale is not known from the starting point (e.g., a squared norm at zero): the problem should
  * be formulated with constraints and a cost of order one (see Sandals::OptimalControlProblem).
  * \param[in] gradient_norm The largest absolute entry of the gradient.
  * \return The scaling factor.
  */
  inline double gradient_scaling(double const gradient_norm)
  {
    if (!std::isfinite(gradient_norm) || gradient_norm <= MAX_GRADIENT) {return 1.0;}
    return std::max(MAX_GRADIENT/gradient_norm, MIN_SCALING);
  }

  /**
  * Scaling of an NLP that provides structural scaling factors (scaled() and scaling(z_scale,
  * c_scale), e.g., from the nominal magnitudes of an optimal control problem). On top of them, each
  * constraint row and the objective are scaled down by their gradients at the starting point (the
  * guess of the NLP), in the scaled variables (see gradient_scaling()): IPOPT's gradient-based
  * scaling, applied after the structural one, which IPOPT's own options do not combine. It corrects
  * the rows whose structural factor is too large (e.g., an algebraic row scaled as a small state).
  * \param[in] nlp The nonlinear program.
  * \param[out] z_scale The variables scaling factors.
  * \param[out] c_scale The constraints scaling factors.
  * \return The objective scaling factor.
  */
  template <typename NLP>
  double nlp_scaling(NLP const & nlp, Eigen::Vector<double, Eigen::Dynamic> & z_scale, Eigen::Vector<double, Eigen::Dynamic> & c_scale)
  {
    using VectorX = Eigen::Vector<double, Eigen::Dynamic>;
    nlp.scaling(z_scale, c_scale);
    VectorX const & z{nlp.guess()};
    VectorX const values{nlp.jacobian_values(z)};
    auto const & rows{nlp.jacobian_rows()};
    auto const & cols{nlp.jacobian_cols()};
    VectorX row_norm{VectorX::Zero(nlp.constraints_number())};
    for (std::size_t e{0}; e < rows.size(); ++e) {
      row_norm(rows[e]) = std::max(row_norm(rows[e]), std::abs(c_scale(rows[e])*values(e)/z_scale(cols[e])));
    }
    c_scale = c_scale.cwiseProduct(row_norm.unaryExpr([] (double const v) {return gradient_scaling(v);}));
    return gradient_scaling(nlp.objective_gradient(z).cwiseQuotient(z_scale).template lpNorm<Eigen::Infinity>());
  }

  /**
  * \brief Result of an IPOPT solve: the last iterate, its multipliers, and the progress.
  *
  * The multipliers follow IPOPT's sign convention, i.e., of the Lagrangian \f$ f + \boldsymbol{
  * \lambda}^\top\mathbf{c} - \mathbf{z}_L^\top(\mathbf{z} - \mathbf{z}_L) + \ldots \f$. A result can
  * warm-start a later solve of an NLP of the same size (e.g., the next step of a continuation).
  */
  struct IpoptResult
  {
    using VectorX = Eigen::Vector<double, Eigen::Dynamic>; /**< Dynamic vector type. */

    Ipopt::ApplicationReturnStatus status{Ipopt::Internal_Error}; /**< Return status of IPOPT. */
    double  objective{std::numeric_limits<double>::quiet_NaN()};  /**< Objective at the last iterate. */
    VectorX z;        /**< Last iterate (the variables). */
    VectorX lambda;   /**< Multipliers of the constraints. */
    VectorX z_lower;  /**< Multipliers of the lower bounds of the variables. */
    VectorX z_upper;  /**< Multipliers of the upper bounds of the variables. */
    std::vector<IpoptIteration> history; /**< Progress of the iterations. */

    /** \return True if IPOPT found an optimal solution (at its tolerance). */
    bool optimal() const {return this->status == Ipopt::Solve_Succeeded;}

    /** \return True if IPOPT stopped at an optimal or at an acceptable point. */
    bool acceptable() const {return this->optimal() || this->status == Ipopt::Solved_To_Acceptable_Level;}

    /** \return The number of iterations. */
    Integer iterations() const {return this->history.empty() ? 0 : this->history.back().iteration;}
  };

  /**
  * \brief IPOPT interface for a sparse nonlinear program (NLP).
  *
  * Thin adapter exposing an NLP as an Ipopt::TNLP. The NLP class must provide (in double precision):
  * - variables_number(), constraints_number(), jacobian_nnz(), hessian_nnz();
  * - jacobian_rows(), jacobian_cols(), hessian_rows(), hessian_cols() (lower triangle);
  * - bounds(z_lower, z_upper, c_lower, c_upper), with infinite bounds as infinity;
  * - guess(), the starting point;
  * - objective(z), objective_gradient(z), constraints(z), jacobian_values(z), and
  *   hessian_values(z, sigma, lambda);
  * - optionally scaled() and scaling(z_scale, c_scale), its structural scaling (see nlp_scaling()).
  * Sandals::Collocation and Sandals::MultipleShooting are such classes. Infinite bounds are mapped
  * to IPOPT's infinity (\f$ \pm 10^{19} \f$ by default).
  *
  * When the NLP is scaled, its variables are scaled by the NLP (by the nominal magnitudes of the
  * problem), and the constraints and the objective by their gradients (see nlp_scaling()).
  * \tparam NLP The nonlinear program type.
  */
  template <typename NLP>
  class IpoptAdapter : public Ipopt::TNLP
  {
  public:
    using Real = Ipopt::Number; /**< Scalar number type (IPOPT is double precision). */
    using VectorX = Eigen::Vector<Real, Eigen::Dynamic>; /**< Dynamic vector type. */

  private:
    NLP &         m_nlp;                /**< Nonlinear program. */
    Real          m_infinity{1.0e19};   /**< Value used by IPOPT as infinity. */
    IpoptResult   m_result;             /**< Last iterate, multipliers and progress. */
    IpoptResult const * m_warm{nullptr}; /**< Multipliers to start from (warm start), if any. */

    /** View an IPOPT array as an Eigen vector. */
    static Eigen::Map<VectorX const> map(Ipopt::Index const n, Real const * x) {return Eigen::Map<VectorX const>(x, n);}

    /**
    * Run an evaluation, reporting failure to IPOPT (which then backtracks) if it throws or produces
    * non-finite values.
    */
    template <typename Evaluation>
    static bool evaluate(Evaluation && evaluation)
    {
      try {
        return evaluation();
      } catch (std::exception const &) {
        return false;
      }
    }

  public:
  public:
    /**
    * Class constructor.
    * \param[in] t_nlp The nonlinear program (its guess is used as starting point).
    * \param[in] t_warm If not null, the multipliers of a previous solve to start from (they are used
    * only if their sizes match the NLP).
    */
    explicit IpoptAdapter(NLP & t_nlp, IpoptResult const * t_warm = nullptr) : m_nlp(t_nlp), m_warm(t_warm) {}

    /** \param[in] t_infinity The value used by IPOPT as infinity (option nlp_upper_bound_inf). */
    void infinity(Real const t_infinity) {this->m_infinity = t_infinity;}

    /** \return The last iterate, its multipliers and the progress of the solve. */
    IpoptResult const & result() const {return this->m_result;}

    bool intermediate_callback(Ipopt::AlgorithmMode mode, Ipopt::Index iter, Real obj_value, Real inf_pr,
      Real inf_du, Real mu, Real /*d_norm*/, Real /*regularization_size*/, Real /*alpha_du*/, Real /*alpha_pr*/,
      Ipopt::Index /*ls_trials*/, Ipopt::IpoptData const * /*ip_data*/, Ipopt::IpoptCalculatedQuantities * /*ip_cq*/) override
    {
      this->m_result.history.push_back({iter, obj_value, inf_pr, inf_du, mu, mode == Ipopt::RestorationPhaseMode});
      return true;
    }

    bool get_nlp_info(Ipopt::Index & n, Ipopt::Index & m, Ipopt::Index & nnz_jac_g, Ipopt::Index & nnz_h_lag,
      IndexStyleEnum & index_style) override
    {
      n = this->m_nlp.variables_number();
      m = this->m_nlp.constraints_number();
      nnz_jac_g = this->m_nlp.jacobian_nnz();
      nnz_h_lag = this->m_nlp.hessian_nnz();
      index_style = TNLP::C_STYLE;
      return true;
    }

    bool get_bounds_info(Ipopt::Index n, Real * x_l, Real * x_u, Ipopt::Index m, Real * g_l, Real * g_u) override
    {
      VectorX z_l, z_u, c_l, c_u;
      this->m_nlp.bounds(z_l, z_u, c_l, c_u);
      Real const inf{this->m_infinity};
      auto clip = [inf] (Real const v) {return std::isinf(v) ? (v > 0 ? inf : -inf) : v;};
      for (Ipopt::Index i{0}; i < n; ++i) {x_l[i] = clip(z_l(i)); x_u[i] = clip(z_u(i));}
      for (Ipopt::Index i{0}; i < m; ++i) {g_l[i] = clip(c_l(i)); g_u[i] = clip(c_u(i));}
      return true;
    }

    bool get_scaling_parameters(Real & obj_scaling, bool & use_x_scaling, Ipopt::Index n, Real * x_scaling,
      bool & use_g_scaling, Ipopt::Index m, Real * g_scaling) override
    {
      obj_scaling = 1.0;
      use_x_scaling = use_g_scaling = false;
      if constexpr (HasScaling<NLP>::value) {
        if (!this->m_nlp.scaled()) {return true;}
        VectorX z_scale, c_scale;
        obj_scaling = nlp_scaling(this->m_nlp, z_scale, c_scale);
        Eigen::Map<VectorX>(x_scaling, n) = z_scale;
        Eigen::Map<VectorX>(g_scaling, m) = c_scale;
        use_x_scaling = use_g_scaling = true;
      }
      return true;
    }

    bool get_starting_point(Ipopt::Index n, bool init_x, Real * x, bool init_z, Real * z_L, Real * z_U,
      Ipopt::Index m, bool init_lambda, Real * lambda) override
    {
      IpoptResult const * warm{this->m_warm};
      bool const warm_z{warm != nullptr && warm->z_lower.size() == n && warm->z_upper.size() == n};
      bool const warm_lambda{warm != nullptr && warm->lambda.size() == m};
      if (init_x) {Eigen::Map<VectorX>(x, n) = this->m_nlp.guess();}
      if (init_z) {
        if (warm_z) {Eigen::Map<VectorX>(z_L, n) = warm->z_lower; Eigen::Map<VectorX>(z_U, n) = warm->z_upper;}
        else {std::fill(z_L, z_L + n, 0.0); std::fill(z_U, z_U + n, 0.0);}
      }
      if (init_lambda) {
        if (warm_lambda) {Eigen::Map<VectorX>(lambda, m) = warm->lambda;}
        else {std::fill(lambda, lambda + m, 0.0);}
      }
      return true;
    }

    bool eval_f(Ipopt::Index n, Real const * x, bool /*new_x*/, Real & obj_value) override
    {
      return evaluate([&] {
        obj_value = this->m_nlp.objective(map(n, x));
        return std::isfinite(obj_value);
      });
    }

    bool eval_grad_f(Ipopt::Index n, Real const * x, bool /*new_x*/, Real * grad_f) override
    {
      return evaluate([&] {
        Eigen::Map<VectorX> gradient(grad_f, n);
        gradient = this->m_nlp.objective_gradient(map(n, x));
        return gradient.allFinite();
      });
    }

    bool eval_g(Ipopt::Index n, Real const * x, bool /*new_x*/, Ipopt::Index m, Real * g) override
    {
      return evaluate([&] {
        Eigen::Map<VectorX> constraints(g, m);
        constraints = this->m_nlp.constraints(map(n, x));
        return constraints.allFinite();
      });
    }

    bool eval_jac_g(Ipopt::Index n, Real const * x, bool /*new_x*/, Ipopt::Index /*m*/, Ipopt::Index nele_jac,
      Ipopt::Index * iRow, Ipopt::Index * jCol, Real * values) override
    {
      // First call: sparsity pattern only
      if (values == nullptr) {
        std::copy(this->m_nlp.jacobian_rows().begin(), this->m_nlp.jacobian_rows().end(), iRow);
        std::copy(this->m_nlp.jacobian_cols().begin(), this->m_nlp.jacobian_cols().end(), jCol);
        return true;
      }
      return evaluate([&] {
        Eigen::Map<VectorX> jacobian(values, nele_jac);
        jacobian = this->m_nlp.jacobian_values(map(n, x));
        return jacobian.allFinite();
      });
    }

    bool eval_h(Ipopt::Index n, Real const * x, bool /*new_x*/, Real obj_factor, Ipopt::Index m, Real const * lambda,
      bool /*new_lambda*/, Ipopt::Index nele_hess, Ipopt::Index * iRow, Ipopt::Index * jCol, Real * values) override
    {
      // First call: sparsity pattern only (lower triangle)
      if (values == nullptr) {
        std::copy(this->m_nlp.hessian_rows().begin(), this->m_nlp.hessian_rows().end(), iRow);
        std::copy(this->m_nlp.hessian_cols().begin(), this->m_nlp.hessian_cols().end(), jCol);
        return true;
      }
      return evaluate([&] {
        Eigen::Map<VectorX> hessian(values, nele_hess);
        hessian = this->m_nlp.hessian_values(map(n, x), obj_factor, VectorX(map(m, lambda)));
        return hessian.allFinite();
      });
    }

    void finalize_solution(Ipopt::SolverReturn /*status*/, Ipopt::Index n, Real const * x, Real const * z_L,
      Real const * z_U, Ipopt::Index m, Real const * /*g*/, Real const * lambda, Real obj_value,
      Ipopt::IpoptData const * /*ip_data*/, Ipopt::IpoptCalculatedQuantities * /*ip_cq*/) override
    {
      this->m_result.z       = map(n, x);
      this->m_result.z_lower = map(n, z_L);
      this->m_result.z_upper = map(n, z_U);
      this->m_result.lambda  = map(m, lambda);
      this->m_result.objective = obj_value;
    }

  }; // class IpoptAdapter

  /**
  * \brief Options passed to IPOPT, grouped by type.
  */
  struct IpoptOptions
  {
    std::map<std::string, std::string> strings;  /**< String options, e.g., {"linear_solver", "mumps"}. */
    std::map<std::string, double>      numerics; /**< Numeric options, e.g., {"tol", 1e-10}. */
    std::map<std::string, int>         integers; /**< Integer options, e.g., {"print_level", 0}. */
  };

  /**
  * Solve a nonlinear program (e.g., the multiple shooting or collocation transcription of an optimal
  * control problem) with IPOPT, starting from the current guess of the nonlinear program.
  *
  * IPOPT's defaults apply, except for a tight convergence tolerance (tol \f$ 10^{-12} \f$) and the
  * scaling: a scaled NLP (see nlp_scaling()) uses its own scaling unless the option
  * nlp_scaling_method is given. Both can be overridden through the options. With a
  * warm start, the multipliers of the previous solve are used as well, and unless the options say
  * otherwise IPOPT starts close to them (warm_start_init_point, a small initial barrier, and small
  * pushes from the bounds).
  *
  * The guess of the NLP is updated with the last iterate only if IPOPT stopped at an optimal or at
  * an acceptable point; the last iterate is always in the result.
  * \param[in,out] nlp The nonlinear program.
  * \param[in] options IPOPT options.
  * \param[in] warm If not null, the result of a previous solve of an NLP of the same size, whose
  * multipliers are the starting point of the multipliers.
  * \return The result of the solve.
  */
  template <typename NLP>
  IpoptResult ipopt_solve(NLP & nlp, IpoptOptions const & options, IpoptResult const * warm = nullptr)
  {
    #define CMD "Sandals::ipopt_solve(...): "
    Ipopt::SmartPtr<IpoptAdapter<NLP>> tnlp{new IpoptAdapter<NLP>(nlp, warm)};
    Ipopt::SmartPtr<Ipopt::IpoptApplication> app{IpoptApplicationFactory()};
    app->RethrowNonIpoptException(false);
    auto set = [&app] (std::string const & name, auto const & value) {
      bool ok;
      if constexpr (std::is_same_v<std::decay_t<decltype(value)>, std::string>) {ok = app->Options()->SetStringValue(name, value);}
      else if constexpr (std::is_integral_v<std::decay_t<decltype(value)>>) {ok = app->Options()->SetIntegerValue(name, value);}
      else {ok = app->Options()->SetNumericValue(name, value);}
      SANDALS_ASSERT(ok, CMD "invalid option " << name << ".");
    };
    auto given = [&options] (std::string const & name) {
      return options.strings.count(name) + options.numerics.count(name) + options.integers.count(name) > 0;
    };
    // Defaults of Sandals, applied before (and so overridden by) the options
    set("tol", 1.0e-12);
    if constexpr (HasScaling<NLP>::value) {
      if (nlp.scaled()) {set("nlp_scaling_method", std::string("user-scaling"));}
    }
    if (warm != nullptr && warm->lambda.size() == nlp.constraints_number()) {
      set("warm_start_init_point", std::string("yes"));
      if (!given("mu_init")) {set("mu_init", 1.0e-6);}
      if (!given("warm_start_bound_push")) {set("warm_start_bound_push", 1.0e-9);}
      if (!given("warm_start_mult_bound_push")) {set("warm_start_mult_bound_push", 1.0e-9);}
    }
    for (auto const & [name, value] : options.strings) {set(name, value);}
    for (auto const & [name, value] : options.numerics) {set(name, value);}
    for (auto const & [name, value] : options.integers) {set(name, value);}
    #undef CMD

    IpoptResult result;
    result.status = app->Initialize();
    if (result.status != Ipopt::Solve_Succeeded) {return result;}
    result.status = app->OptimizeTNLP(Ipopt::SmartPtr<Ipopt::TNLP>(GetRawPtr(tnlp)));
    Ipopt::ApplicationReturnStatus const status{result.status};
    result = tnlp->result();
    result.status = status;
    if (result.acceptable() && result.z.size() == nlp.variables_number()) {nlp.guess(result.z);}
    return result;
  }

  /**
  * Solve a nonlinear program with IPOPT (see the other overload), returning the status and, through
  * the arguments, the objective, the progress and the constraints multipliers of the last iterate.
  * \param[in,out] nlp The nonlinear program.
  * \param[in] options IPOPT options.
  * \param[out] objective The objective value at the last iterate.
  * \param[out] history If not null, the progress of the iterations.
  * \param[out] multipliers If not null, the constraints multipliers at the last iterate.
  * \return The IPOPT application return status.
  */
  template <typename NLP>
  Ipopt::ApplicationReturnStatus ipopt_solve(NLP & nlp, IpoptOptions const & options, double & objective,
    std::vector<IpoptIteration> * history = nullptr, Eigen::Vector<double, Eigen::Dynamic> * multipliers = nullptr)
  {
    IpoptResult const result{ipopt_solve(nlp, options)};
    objective = result.objective;
    if (history != nullptr) {*history = result.history;}
    if (multipliers != nullptr) {*multipliers = result.lambda;}
    return result.status;
  }

} // namespace Sandals

#endif // SANDALS_IPOPT_HH
