#include "stats.h"
#include "variogram.h"
#include "data_structures.h"

#include <algorithm>
#include <cfloat>    // per DBL_MAX
#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <math.h>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>

#define _USE_MATH_DEFINES

using namespace std;

namespace
{
const uint kMaxNestedStructures = 3;
const uint kDEPopulationMultiplier = 15;
const double kDEMutationFactor = 0.8;
const double kDECrossoverRate = 0.9;
const uint kDEMaxIterations = 1000;
const uint kDEConvergenceWindow = 50;
const double kDERelativeImprovement = 1e-6;
const uint kLMMaxIterations = 250;
const double kLMGradientTolerance = 1e-8;
const double kFiniteDifferenceStep = 1e-5;
const double kPenaltyValue = 1e12;
const double kTargetTotalSill = 1.0;
const double kMinRangeFractionOfMaxLag = 0.05;
const double kMaxRangeMultiplierOfMaxLag = 1.10;

const vector<string> kVariogramTypes = {"Sph", "Gau", "Exp"};

struct FitPoint
{
    double h;
    double gamma;
    double weight;
};

struct EvaluationResult
{
    vector<double> residuals;
    double objective = DBL_MAX;
};

struct CandidateFit
{
    variogram model;
    double objective = DBL_MAX;
    double score = DBL_MAX;
    bool valid = false;
};

double clamp_value(const double value, const double lower, const double upper)
{
    return std::max(lower, std::min(value, upper));
}

double safe_exp(const double value)
{
    return std::exp(clamp_value(value, -60.0, 60.0));
}

double sigmoid_value(const double value)
{
    if (value >= 0.0)
    {
        const double exp_term = std::exp(-clamp_value(value, 0.0, 60.0));
        return 1.0 / (1.0 + exp_term);
    }

    const double exp_term = std::exp(clamp_value(value, -60.0, 0.0));
    return exp_term / (1.0 + exp_term);
}

double logit_value(const double probability)
{
    const double clamped = clamp_value(probability, 1e-6, 1.0 - 1e-6);
    return std::log(clamped / (1.0 - clamped));
}

double wrap_azimuth_deg(const double value)
{
    double wrapped = std::fmod(value, 180.0);
    if (wrapped < 0.0)
        wrapped += 180.0;

    return wrapped;
}

double structure_response(const string &type, const double h, const double range)
{
    const double safe_range = std::max(range, 1e-12);

    if (type == "Sph")
    {
        if (h <= safe_range)
        {
            const double hr = h / safe_range;
            return (1.5 * hr) - (0.5 * hr * hr * hr);
        }

        return 1.0;
    }

    if (type == "Gau")
    {
        const double hr = h / safe_range;
        return 1.0 - std::exp(-(hr * hr));
    }

    return 1.0 - std::exp(-(h / safe_range));
}

double isotropic_structure_range(const variogram_structure &structure)
{
    if (structure.range_max > 0.0 && structure.range_min > 0.0)
        return std::sqrt(structure.range_max * structure.range_min);

    if (structure.range > 0.0)
        return structure.range;

    return structure.range_max;
}

vector<FitPoint> build_fit_points(const exp_variog &ev)
{
    vector<FitPoint> points;
    const size_t point_count = std::min(ev.gamma.size(), ev.N.size());

    for (size_t i = 0; i < point_count; ++i)
    {
        const double h = (i < ev.h.size()) ? ev.h.at(i) : 0.0;
        const double gamma = ev.gamma.at(i);

        if (!std::isfinite(gamma))
            continue;

        const double n_pairs = static_cast<double>(ev.N.at(i));
        if (n_pairs <= 0.0 && i != 0)
            continue;

        const double scale = std::max(1.0, h);
        const double weight = std::max(1.0, (n_pairs > 0.0) ? (n_pairs / scale) : (1.0 / scale));
        points.push_back(FitPoint{h, gamma, weight});
    }

    if (points.empty())
        points.push_back(FitPoint{0.0, 0.0, 1.0});

    return points;
}

double estimate_total_sill(const vector<FitPoint> &points)
{
    double max_gamma = 1.0;
    for (size_t i = 0; i < points.size(); ++i)
    {
        if (points.at(i).gamma > max_gamma)
            max_gamma = points.at(i).gamma;
    }

    double weighted_tail = 0.0;
    double total_weight = 0.0;
    size_t tail_points = 0;

    for (size_t idx = points.size(); idx > 0 && tail_points < 4; --idx)
    {
        const FitPoint &point = points.at(idx - 1);
        if (point.h <= 0.0)
            continue;

        weighted_tail += point.gamma * point.weight;
        total_weight += point.weight;
        ++tail_points;
    }

    const double tail_average = (total_weight > 0.0) ? (weighted_tail / total_weight) : max_gamma;
    return std::max(std::max(max_gamma, tail_average), 1e-3);
}

double estimate_initial_nugget(const vector<FitPoint> &points, const double total_sill)
{
    if (points.empty())
        return 0.0;

    double nugget = 0.0;
    if (points.front().h <= 1e-9)
        nugget = std::max(0.0, points.front().gamma);
    else
        nugget = std::max(0.0, std::min(points.front().gamma, 0.2 * total_sill));

    return std::min(nugget, 0.8 * total_sill);
}

void estimate_range_limits(const vector<FitPoint> &points,
                           double &min_positive_lag,
                           double &max_lag,
                           double &min_allowed_range,
                           double &max_allowed_range)
{
    min_positive_lag = DBL_MAX;
    max_lag = 1.0;

    for (size_t i = 0; i < points.size(); ++i)
    {
        if (points.at(i).h > 0.0)
        {
            min_positive_lag = std::min(min_positive_lag, points.at(i).h);
            max_lag = std::max(max_lag, points.at(i).h);
        }
    }

    if (min_positive_lag == DBL_MAX)
        min_positive_lag = 1.0;

    min_allowed_range = std::max(std::max(1e-6, min_positive_lag), kMinRangeFractionOfMaxLag * max_lag);
    max_allowed_range = std::max(min_allowed_range, kMaxRangeMultiplierOfMaxLag * max_lag);
}

void append_type_combinations(const uint structure_count,
                              vector<string> &current,
                              vector<vector<string>> &combinations)
{
    if (current.size() == structure_count)
    {
        combinations.push_back(current);
        return;
    }

    for (size_t i = 0; i < kVariogramTypes.size(); ++i)
    {
        current.push_back(kVariogramTypes.at(i));
        append_type_combinations(structure_count, current, combinations);
        current.pop_back();
    }
}

vector<vector<string>> build_type_combinations(const uint structure_count)
{
    vector<vector<string>> combinations;
    vector<string> current;
    append_type_combinations(structure_count, current, combinations);
    return combinations;
}

vector<double> build_seed_parameters(const uint structure_count,
                                     const vector<FitPoint> &points,
                                     const double total_sill,
                                     const uint seed_index,
                                     std::mt19937 &rng,
                                     const double forced_nugget = std::numeric_limits<double>::quiet_NaN())
{
    vector<double> theta(1 + 4 * structure_count, 0.0);
    std::normal_distribution<double> noise(0.0, 0.35);

    double min_h = 1.0;
    double max_h = 1.0;
    double min_allowed_range = 1e-6;
    double max_allowed_range = max_h;
    estimate_range_limits(points, min_h, max_h, min_allowed_range, max_allowed_range);

    const double nugget_guess = std::isfinite(forced_nugget)
                                    ? clamp_value(forced_nugget, 1e-9, std::max(1e-9, total_sill * 0.99))
                                    : std::max(1e-6, estimate_initial_nugget(points, total_sill));
    theta.at(0) = std::log(nugget_guess);
    if (seed_index > 0 && !std::isfinite(forced_nugget))
        theta.at(0) += 0.25 * noise(rng);

    for (uint i = 0; i < structure_count; ++i)
    {
        theta.at(1 + i) = (seed_index == 0) ? 0.0 : noise(rng);

        const double fraction = static_cast<double>(i + 1) / static_cast<double>(structure_count + 1);
        double target_range = min_h + ((max_h - min_h) * fraction);
        if (seed_index > 0)
            target_range *= std::max(0.25, 1.0 + (0.4 * noise(rng)));
        target_range = clamp_value(target_range, min_allowed_range, max_allowed_range);
        theta.at(1 + structure_count + i) = std::log(std::max(target_range, 1e-6));

        double ratio_guess = std::max(0.15, 1.0 - (0.15 * static_cast<double>(i)));
        if (seed_index > 0)
            ratio_guess = clamp_value(ratio_guess + (0.15 * noise(rng)), 0.05, 0.99);
        theta.at(1 + (2 * structure_count) + i) = logit_value(ratio_guess);

        double azimuth_guess = wrap_azimuth_deg((180.0 / std::max(1u, structure_count)) * i);
        if (seed_index > 0)
            azimuth_guess = wrap_azimuth_deg(azimuth_guess + (20.0 * noise(rng)));
        theta.at(1 + (3 * structure_count) + i) = azimuth_guess;
    }

    return theta;
}

bool decode_parameters(const vector<double> &theta,
                       const vector<string> &types,
                       const vector<FitPoint> &points,
                       const double total_sill,
                       variogram &model,
                       const double forced_nugget = std::numeric_limits<double>::quiet_NaN())
{
    const uint structure_count = static_cast<uint>(types.size());
    if (theta.size() != (1 + (4 * structure_count)))
        return false;

    model = variogram();
    model.clear_structures();
    model.nugget = std::isfinite(forced_nugget) ? forced_nugget : safe_exp(theta.at(0));
    if (!std::isfinite(model.nugget) || model.nugget >= total_sill)
        return false;

    vector<double> logits(structure_count, 0.0);
    for (uint i = 0; i < structure_count; ++i)
        logits.at(i) = theta.at(1 + i);

    const double max_logit = *std::max_element(logits.begin(), logits.end());
    vector<double> softmax_weights(structure_count, 0.0);
    double softmax_sum = 0.0;
    for (uint i = 0; i < structure_count; ++i)
    {
        softmax_weights.at(i) = std::exp(logits.at(i) - max_logit);
        softmax_sum += softmax_weights.at(i);
    }

    if (softmax_sum <= 0.0)
        return false;

    const double partial_budget = total_sill - model.nugget;
    if (partial_budget <= 0.0)
        return false;

    double min_h = 1.0;
    double max_h = 1.0;
    double min_allowed_range = 1e-6;
    double max_allowed_range = max_h;
    estimate_range_limits(points, min_h, max_h, min_allowed_range, max_allowed_range);

    for (uint i = 0; i < structure_count; ++i)
    {
        variogram_structure component;
        const double component_sill = (softmax_weights.at(i) / softmax_sum) * partial_budget;

        // Cap the scale parameter so that the practical range stays within the data range.
        // For Exp the practical range is 3x the scale; for Gau it is sqrt(3)x the scale.
        double type_max_range = max_allowed_range;
        if (types.at(i) == "Exp")
            type_max_range = std::max(min_allowed_range, max_allowed_range / 3.0);
        else if (types.at(i) == "Gau")
            type_max_range = std::max(min_allowed_range, max_allowed_range / std::sqrt(3.0));

        const double major_range = clamp_value(safe_exp(theta.at(1 + structure_count + i)),
                               min_allowed_range,
                               type_max_range);
        const double anisotropy_ratio = clamp_value(sigmoid_value(theta.at(1 + (2 * structure_count) + i)), 1e-4, 1.0);
        const double azimuth_deg = wrap_azimuth_deg(theta.at(1 + (3 * structure_count) + i));

        if (!std::isfinite(component_sill) || component_sill < 0.0)
            return false;
        if (!std::isfinite(major_range) || major_range < 0.0)
            return false;

        component.sill = component_sill;
        component.type = types.at(i);
        component.set_range(major_range * anisotropy_ratio, major_range);
        component.set_azimuth(azimuth_deg);

        model.structures.push_back(component);
    }

    model.sync_legacy_fields();
    if (model.total_sill() > (kTargetTotalSill + 1e-9))
        return false;

    return model.has_nested_structures();
}

EvaluationResult evaluate_model(const variogram &model,
                                const vector<FitPoint> &points,
                                const double gradient_weight)
{
    EvaluationResult result;
    vector<double> predictions(points.size(), 0.0);
    result.residuals.reserve((2 * points.size()) + (2 * model.structures.size()));

    for (size_t i = 0; i < points.size(); ++i)
    {
        predictions.at(i) = give_gamma_from_lag(model, points.at(i).h);
        const double weighted_residual = std::sqrt(points.at(i).weight) * (predictions.at(i) - points.at(i).gamma);
        result.residuals.push_back(weighted_residual);
    }

    if (gradient_weight > 0.0)
    {
        for (size_t i = 1; i < points.size(); ++i)
        {
            const double edge_weight = gradient_weight * std::min(points.at(i - 1).weight, points.at(i).weight);
            const double delta_model = predictions.at(i) - predictions.at(i - 1);
            const double delta_exp = points.at(i).gamma - points.at(i - 1).gamma;
            result.residuals.push_back(std::sqrt(edge_weight) * (delta_model - delta_exp));
        }
    }

    for (size_t i = 0; i < model.structures.size(); ++i)
    {
        const variogram_structure &component = model.structures.at(i);
        result.residuals.push_back(1e-3 * (1.0 - component.anisotropy_ratio));
        result.residuals.push_back(1e-4 * std::sin(component.azimuth));
    }

    result.objective = std::inner_product(result.residuals.begin(),
                                          result.residuals.end(),
                                          result.residuals.begin(),
                                          0.0);
    return result;
}

EvaluationResult evaluate_parameters(const vector<double> &theta,
                                     const vector<string> &types,
                                     const vector<FitPoint> &points,
                                     const double total_sill,
                                     const double gradient_weight,
                                     const double forced_nugget = std::numeric_limits<double>::quiet_NaN())
{
    variogram model;
    if (!decode_parameters(theta, types, points, total_sill, model, forced_nugget))
    {
        EvaluationResult invalid_result;
        invalid_result.residuals.assign(1, std::sqrt(kPenaltyValue));
        invalid_result.objective = kPenaltyValue;
        return invalid_result;
    }

    return evaluate_model(model, points, gradient_weight);
}

bool solve_linear_system(vector<vector<double>> matrix,
                         vector<double> rhs,
                         vector<double> &solution)
{
    const size_t n = matrix.size();
    if (rhs.size() != n)
        return false;

    for (size_t i = 0; i < n; ++i)
    {
        size_t pivot = i;
        double max_value = std::abs(matrix.at(i).at(i));

        for (size_t row = i + 1; row < n; ++row)
        {
            const double candidate = std::abs(matrix.at(row).at(i));
            if (candidate > max_value)
            {
                max_value = candidate;
                pivot = row;
            }
        }

        if (max_value < 1e-12)
            return false;

        if (pivot != i)
        {
            std::swap(matrix.at(i), matrix.at(pivot));
            std::swap(rhs.at(i), rhs.at(pivot));
        }

        const double diagonal = matrix.at(i).at(i);
        for (size_t col = i; col < n; ++col)
            matrix.at(i).at(col) /= diagonal;
        rhs.at(i) /= diagonal;

        for (size_t row = 0; row < n; ++row)
        {
            if (row == i)
                continue;

            const double factor = matrix.at(row).at(i);
            if (std::abs(factor) < 1e-18)
                continue;

            for (size_t col = i; col < n; ++col)
                matrix.at(row).at(col) -= factor * matrix.at(i).at(col);

            rhs.at(row) -= factor * rhs.at(i);
        }
    }

    solution = rhs;
    return true;
}

vector<double> refine_with_lm(const vector<double> &initial_theta,
                              const vector<string> &types,
                              const vector<FitPoint> &points,
                              const double total_sill,
                              const double gradient_weight,
                              const double forced_nugget = std::numeric_limits<double>::quiet_NaN())
{
    vector<double> current = initial_theta;
    EvaluationResult current_eval = evaluate_parameters(current, types, points, total_sill, gradient_weight, forced_nugget);
    double lambda = 1e-3;

    for (uint iter = 0; iter < kLMMaxIterations; ++iter)
    {
        const size_t residual_count = current_eval.residuals.size();
        const size_t dim = current.size();
        vector<vector<double>> jacobian(residual_count, vector<double>(dim, 0.0));

        for (size_t col = 0; col < dim; ++col)
        {
            const double step = kFiniteDifferenceStep * std::max(1.0, std::abs(current.at(col)));
            vector<double> plus = current;
            vector<double> minus = current;
            plus.at(col) += step;
            minus.at(col) -= step;

            const EvaluationResult eval_plus = evaluate_parameters(plus, types, points, total_sill, gradient_weight, forced_nugget);
            const EvaluationResult eval_minus = evaluate_parameters(minus, types, points, total_sill, gradient_weight, forced_nugget);

            if (eval_plus.residuals.size() != residual_count || eval_minus.residuals.size() != residual_count)
                continue;

            for (size_t row = 0; row < residual_count; ++row)
            {
                jacobian.at(row).at(col) = (eval_plus.residuals.at(row) - eval_minus.residuals.at(row)) / (2.0 * step);
            }
        }

        vector<double> gradient(dim, 0.0);
        vector<vector<double>> hessian(dim, vector<double>(dim, 0.0));
        for (size_t row = 0; row < residual_count; ++row)
        {
            for (size_t col = 0; col < dim; ++col)
            {
                gradient.at(col) += jacobian.at(row).at(col) * current_eval.residuals.at(row);

                for (size_t other = col; other < dim; ++other)
                    hessian.at(col).at(other) += jacobian.at(row).at(col) * jacobian.at(row).at(other);
            }
        }

        for (size_t col = 0; col < dim; ++col)
        {
            for (size_t other = 0; other < col; ++other)
                hessian.at(col).at(other) = hessian.at(other).at(col);
        }

        double gradient_norm = 0.0;
        for (size_t col = 0; col < dim; ++col)
            gradient_norm += gradient.at(col) * gradient.at(col);
        gradient_norm = std::sqrt(gradient_norm);

        if (gradient_norm < kLMGradientTolerance)
            break;

        for (size_t col = 0; col < dim; ++col)
            hessian.at(col).at(col) += lambda * std::max(1.0, hessian.at(col).at(col));

        vector<double> rhs(dim, 0.0);
        for (size_t col = 0; col < dim; ++col)
            rhs.at(col) = -gradient.at(col);

        vector<double> delta;
        if (!solve_linear_system(hessian, rhs, delta))
        {
            lambda = std::min(1e12, lambda * 10.0);
            continue;
        }

        vector<double> trial = current;
        for (size_t col = 0; col < dim; ++col)
            trial.at(col) += delta.at(col);

        const EvaluationResult trial_eval = evaluate_parameters(trial, types, points, total_sill, gradient_weight, forced_nugget);
        if (trial_eval.objective < current_eval.objective)
        {
            current = trial;
            current_eval = trial_eval;
            lambda = std::max(1e-6, lambda * 0.5);
        }
        else
        {
            lambda = std::min(1e12, lambda * 5.0);
        }
    }

    return current;
}

double selection_score(const double objective, const size_t residual_count, const uint structure_count)
{
    const double sample_count = static_cast<double>(std::max<size_t>(1, residual_count));
    const double parameter_count = 1.0 + (4.0 * static_cast<double>(structure_count));
    return (sample_count * std::log(std::max(objective / sample_count, 1e-12))) +
           (parameter_count * std::log(sample_count)) +
           (1e-3 * static_cast<double>(structure_count));
}

CandidateFit fit_type_combination(const vector<string> &types,
                                  const vector<FitPoint> &points,
                                  const double total_sill,
                                  const double gradient_weight,
                                  std::mt19937 &rng,
                                  const double forced_nugget = std::numeric_limits<double>::quiet_NaN())
{
    const uint structure_count = static_cast<uint>(types.size());
    const size_t dim = 1 + (4 * structure_count);
    const size_t population_size = std::max<size_t>(kDEPopulationMultiplier * dim, 20);

    vector<vector<double>> population(population_size);
    vector<EvaluationResult> evaluations(population_size);
    size_t best_index = 0;

    for (size_t i = 0; i < population_size; ++i)
    {
        population.at(i) = build_seed_parameters(structure_count, points, total_sill, static_cast<uint>(i), rng, forced_nugget);
        evaluations.at(i) = evaluate_parameters(population.at(i), types, points, total_sill, gradient_weight, forced_nugget);
        if (evaluations.at(i).objective < evaluations.at(best_index).objective)
            best_index = i;
    }

    std::uniform_real_distribution<double> uniform01(0.0, 1.0);
    vector<double> best_history;
    best_history.reserve(kDEMaxIterations + 1);
    best_history.push_back(evaluations.at(best_index).objective);

    for (uint generation = 0; generation < kDEMaxIterations; ++generation)
    {
        for (size_t i = 0; i < population_size; ++i)
        {
            size_t a = i;
            size_t b = i;
            size_t c = i;

            while (a == i)
                a = static_cast<size_t>(uniform01(rng) * population_size) % population_size;
            while (b == i || b == a)
                b = static_cast<size_t>(uniform01(rng) * population_size) % population_size;
            while (c == i || c == a || c == b)
                c = static_cast<size_t>(uniform01(rng) * population_size) % population_size;

            vector<double> mutant(dim, 0.0);
            for (size_t col = 0; col < dim; ++col)
            {
                mutant.at(col) = population.at(a).at(col) +
                                 (kDEMutationFactor * (population.at(b).at(col) - population.at(c).at(col)));
            }

            const size_t forced_col = static_cast<size_t>(uniform01(rng) * dim) % dim;
            vector<double> trial = population.at(i);
            for (size_t col = 0; col < dim; ++col)
            {
                if (uniform01(rng) < kDECrossoverRate || col == forced_col)
                    trial.at(col) = mutant.at(col);
            }

            const EvaluationResult trial_eval = evaluate_parameters(trial, types, points, total_sill, gradient_weight, forced_nugget);
            if (trial_eval.objective < evaluations.at(i).objective)
            {
                population.at(i) = trial;
                evaluations.at(i) = trial_eval;

                if (trial_eval.objective < evaluations.at(best_index).objective)
                    best_index = i;
            }
        }

        best_history.push_back(evaluations.at(best_index).objective);
        if (best_history.size() > kDEConvergenceWindow)
        {
            const double previous_best = best_history.at(best_history.size() - 1 - kDEConvergenceWindow);
            const double current_best = best_history.back();
            const double relative_improvement = std::abs(previous_best - current_best) /
                                                std::max(std::abs(previous_best), 1e-12);
            if (relative_improvement < kDERelativeImprovement)
                break;
        }
    }

    vector<double> refined_theta = refine_with_lm(population.at(best_index), types, points, total_sill, gradient_weight, forced_nugget);
    EvaluationResult refined_eval = evaluate_parameters(refined_theta, types, points, total_sill, gradient_weight, forced_nugget);

    variogram refined_model;
    CandidateFit fit;
    fit.valid = decode_parameters(refined_theta, types, points, total_sill, refined_model, forced_nugget);
    fit.model = refined_model;
    fit.objective = refined_eval.objective;
    fit.score = selection_score(refined_eval.objective, refined_eval.residuals.size(), structure_count);
    return fit;
}

bool is_supported_model_type(const variogram_type model_type)
{
    return model_type == variogram_type::SPHERIC ||
           model_type == variogram_type::GAUSSIAN ||
           model_type == variogram_type::EXPONENTIAL;
}

string model_type_to_string(const variogram_type model_type)
{
    switch (model_type)
    {
        case variogram_type::SPHERIC:
            return "Sph";
        case variogram_type::GAUSSIAN:
            return "Gau";
        case variogram_type::EXPONENTIAL:
            return "Exp";
        default:
            throw std::runtime_error("Nested fitting supports only Sph, Gau, Exp models");
    }
}

bool is_direction_disabled(const exp_variog &ev)
{
    return !ev.N.empty() && ev.N.at(0) == 9999;
}

double weighted_average_nugget(const vector<variogram> &models,
                               const vector<bool> &enabled,
                               const vector<double> &weights)
{
    double weighted_sum = 0.0;
    double total_weight = 0.0;

    for (size_t i = 0; i < models.size(); ++i)
    {
        if (!enabled.at(i))
            continue;

        const double w = std::max(1e-6, weights.at(i));
        weighted_sum += w * models.at(i).nugget;
        total_weight += w;
    }

    if (total_weight <= 0.0)
        throw std::runtime_error("No valid directional variogram available for weighted nugget estimation");

    return weighted_sum / total_weight;
}

variogram_type most_frequent_directional_model_type(const vector<variogram> &models,
                                                    const vector<bool> &enabled)
{
    size_t sph_count = 0;
    size_t gau_count = 0;
    size_t exp_count = 0;

    for (size_t i = 0; i < models.size(); ++i)
    {
        if (!enabled.at(i))
            continue;

        const string &type_name = models.at(i).type;
        if (type_name == "Sph")
            ++sph_count;
        else if (type_name == "Gau")
            ++gau_count;
        else if (type_name == "Exp")
            ++exp_count;
        else
            throw std::runtime_error("Unknown directional model type found in first-pass fitting: " + type_name);
    }

    const size_t max_count = std::max(sph_count, std::max(gau_count, exp_count));
    if (max_count == 0)
        throw std::runtime_error("No valid directional model found to select most frequent type");

    size_t winners = 0;
    if (sph_count == max_count)
        ++winners;
    if (gau_count == max_count)
        ++winners;
    if (exp_count == max_count)
        ++winners;

    if (winners != 1)
        throw std::runtime_error("Directional model frequency tie detected; unable to select a unique dominant model type");

    if (sph_count == max_count)
        return variogram_type::SPHERIC;
    if (gau_count == max_count)
        return variogram_type::GAUSSIAN;

    return variogram_type::EXPONENTIAL;
}

CandidateFit fit_nested_constrained(const exp_variog &ev,
                                    const double gradient_weight,
                                    const bool has_model_constraint,
                                    const variogram_type constrained_model,
                                    const bool has_fixed_nugget,
                                    const double fixed_nugget,
                                    const uint fixed_structure_count)
{
    const vector<FitPoint> points = build_fit_points(ev);
    const double total_sill = kTargetTotalSill;
    const double effective_gradient_weight = std::max(0.0, gradient_weight);
    const double forced_nugget = has_fixed_nugget ? fixed_nugget : std::numeric_limits<double>::quiet_NaN();

    if (has_fixed_nugget)
    {
        if (!std::isfinite(fixed_nugget) || fixed_nugget < 0.0 || fixed_nugget >= kTargetTotalSill)
            throw std::runtime_error("Fixed nugget must be finite and in [0, 1)");
    }

    if (has_model_constraint && !is_supported_model_type(constrained_model))
        throw std::runtime_error("Unsupported model type for nested fitting (allowed: SPHERIC, GAUSSIAN, EXPONENTIAL)");

    uint min_structure_count = 1;
    uint max_structure_count = kMaxNestedStructures;
    if (fixed_structure_count > 0)
    {
        if (fixed_structure_count > kMaxNestedStructures)
            throw std::runtime_error("Requested nested structure count is out of range [1, " + std::to_string(kMaxNestedStructures) + "]");

        min_structure_count = fixed_structure_count;
        max_structure_count = fixed_structure_count;
    }

    std::mt19937 rng(5489u);
    CandidateFit best_fit;

    for (uint structure_count = min_structure_count; structure_count <= max_structure_count; ++structure_count)
    {
        vector<vector<string>> type_combinations;
        if (has_model_constraint)
        {
            type_combinations.push_back(vector<string>(structure_count, model_type_to_string(constrained_model)));
        }
        else
        {
            type_combinations = build_type_combinations(structure_count);
        }

        for (size_t combo_index = 0; combo_index < type_combinations.size(); ++combo_index)
        {
            CandidateFit candidate = fit_type_combination(type_combinations.at(combo_index),
                                                          points,
                                                          total_sill,
                                                          effective_gradient_weight,
                                                          rng,
                                                          forced_nugget);

            if (!candidate.valid)
                continue;

            if (!best_fit.valid || candidate.score < best_fit.score)
                best_fit = candidate;
        }
    }

    if (!best_fit.valid)
        throw std::runtime_error("No valid nested variogram candidate found (fallback disabled)");

    best_fit.model.sync_legacy_fields();
    return best_fit;
}

void print_fitted_variogram(const variogram &model, const double objective, const double score)
{
    cout << endl;
    cout << "####################################" << endl;
    cout << "###### FITTED VARIOGRAM MODEL ######" << endl;
    cout << "####################################" << endl;
    cout << "Nested structures: " << model.structures.size() << endl;
    cout << "Objective: " << objective << endl;
    cout << "Selection score: " << score << endl;
    cout << "Nugget: " << model.nugget << endl;
    cout << "Total partial sill: " << model.sill << endl;
    cout << "Total sill: " << model.total_sill() << endl;
    cout << "Dominant model type: " << model.type << endl;
    cout << "Dominant range: " << model.range << endl;

    for (size_t i = 0; i < model.structures.size(); ++i)
    {
        const variogram_structure &component = model.structures.at(i);
        cout << "Structure " << (i + 1)
             << ": type=" << component.type
             << " sill=" << component.sill
             << " range=" << component.range_max
             << " anisotropy_ratio=" << component.anisotropy_ratio
             << " azimuth=" << component.get_azimuth()
             << endl;
    }

    cout << "####################################" << endl;
    cout << "####################################" << endl;
    cout << endl;
}
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
exp_covar experimental_covariance(const vector<double> & values,
                                  const vector<double> & coord_x,
                                  const vector<double> & coord_y,
                                  const vector<double> & coord_z)
{
    exp_covar ec;

    const unsigned int n_points = 15; // fixed number of bins

    double media = mean(values);

    double min_dist = DBL_MAX;
    double max_dist = -DBL_MAX;

    // First pass: compute min and max distance
    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = i+1; j < values.size(); j++)
        {
            double md = sqrt((coord_x.at(i)-coord_x.at(j))*(coord_x.at(i)-coord_x.at(j)) +
                             (coord_y.at(i)-coord_y.at(j))*(coord_y.at(i)-coord_y.at(j)) +
                             (coord_z.at(i)-coord_z.at(j))*(coord_z.at(i)-coord_z.at(j)));

            if(md < 1) md = 0;

            if (md < min_dist) min_dist = md;
            if (md > max_dist) max_dist = md;
        }
    }

    // Build sequence for bins
    double tolerance = (max_dist - min_dist) / (n_points - 1) / 2;

    ec.h.resize(n_points + 1);
    ec.h.at(0) = 0;

    for(unsigned int j = 1; j < ec.h.size(); j++)
    {
        ec.h.at(j) = ec.h.at(j-1) + 2 * tolerance;
    }

    ec.N.resize(n_points, 0);
    ec.cov.resize(n_points);

    std::vector<double> sum_cov(ec.h.size(), 0.0);

    // Second pass: accumulate sums for each bin
#pragma omp parallel for
    for(unsigned int row = 0; row < values.size(); row++)
    {
        for(unsigned int col = row+1; col < values.size(); col++)
        {
            double md = sqrt((coord_x.at(row)-coord_x.at(col))*(coord_x.at(row)-coord_x.at(col)) +
                             (coord_y.at(row)-coord_y.at(col))*(coord_y.at(row)-coord_y.at(col)) +
                             (coord_z.at(row)-coord_z.at(col))*(coord_z.at(row)-coord_z.at(col)));

            if(md < 1) md = 0;

            double mc = (values.at(row) - media) * (values.at(col) - media);
            if(mc < 0.0001) mc = 0.0001;

            // Find the bin
            for(unsigned int j = 1; j < ec.h.size(); j++)
            {
                if(md >= ec.h.at(j-1) && md < ec.h.at(j))
                {
#pragma omp atomic
                    sum_cov.at(j-1) += mc;
#pragma omp atomic
                    ec.N.at(j-1) += 1;
                    break;
                }
            }
        }
    }

    cout << endl;
    cout << "#####################################" << endl;
    cout << "###### EXPERIMENTAL COVARIANCE ######" << endl;
    cout << "#####################################" << endl;

    for(unsigned int j = 1; j < ec.h.size(); j++)
    {
        if (ec.N.at(j-1) > 0)
            ec.cov.at(j-1) = sum_cov.at(j-1) / ec.N.at(j-1);
        else
            ec.cov.at(j-1) = 0;

        cout << ec.N.at(j-1) << " ; " << ec.h.at(j-1) << " ; " << ec.cov.at(j-1) << endl;
    }

    cout << "####################################" << endl;
    cout << "####################################" << endl;
    cout << endl;

    return ec;
}


// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
exp_variog experimental_variogram(const vector<double> & values,
                                  const vector<double> & coord_x,
                                  const vector<double> & coord_y,
                                  const vector<double> & coord_z)
{
    exp_variog ev;

    const unsigned int n_points = 15; // fixed number of bins

    double min_dist = DBL_MAX;
    double max_dist = -DBL_MAX;

    // First pass: compute min and max distance
    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = i+1; j < values.size(); j++)
        {
            double md = sqrt((coord_x.at(i)-coord_x.at(j))*(coord_x.at(i)-coord_x.at(j)) +
                             (coord_y.at(i)-coord_y.at(j))*(coord_y.at(i)-coord_y.at(j)) +
                             (coord_z.at(i)-coord_z.at(j))*(coord_z.at(i)-coord_z.at(j)));

            if(md < 1) md = 0; // punti considerati a distanza 0 se <1 metro

            if (md < min_dist) min_dist = md;
            if (md > max_dist) max_dist = md;
        }
    }

    // Build sequence for bins
    double tolerance = (max_dist - min_dist) / (n_points - 1) / 2;

    ev.h.resize(n_points + 1);
    ev.h.at(0) = 0;

    for(unsigned int j = 1; j < ev.h.size(); j++)
    {
        ev.h.at(j) = ev.h.at(j-1) + 2 * tolerance;
    }

    ev.N.resize(n_points, 0);
    ev.gamma.resize(n_points);

    std::vector<double> sum_gamma(ev.h.size(), 0.0);

    // Second pass: accumulate sums for each bin
#pragma omp parallel for
    for(unsigned int row = 0; row < values.size(); row++)
    {
        for(unsigned int col = row+1; col < values.size(); col++)
        {
            double md = sqrt((coord_x.at(row)-coord_x.at(col))*(coord_x.at(row)-coord_x.at(col)) +
                             (coord_y.at(row)-coord_y.at(col))*(coord_y.at(row)-coord_y.at(col)) +
                             (coord_z.at(row)-coord_z.at(col))*(coord_z.at(row)-coord_z.at(col)));

            if(md < 1) md = 0;

            double mv = (values.at(row) - values.at(col)) * (values.at(row) - values.at(col)) / 2;
            if(mv < 0.0001) mv = 0.0001;

            // Find the bin
            for(unsigned int j = 1; j < ev.h.size(); j++)
            {
                if(md >= ev.h.at(j-1) && md < ev.h.at(j))
                {
#pragma omp atomic
                    sum_gamma.at(j-1) += mv;
#pragma omp atomic
                    ev.N.at(j-1) += 1;
                    break; // since bins are sequential
                }
            }
        }
    }

    cout << endl;
    cout << "####################################" << endl;
    cout << "###### EXPERIMENTAL VARIOGRAM ######" << endl;
    cout << "####################################" << endl;

    for(unsigned int j = 1; j < ev.h.size(); j++)
    {
        if (ev.N.at(j-1) > 0)
            ev.gamma.at(j-1) = sum_gamma.at(j-1) / ev.N.at(j-1);
        else
            ev.gamma.at(j-1) = 0;

        cout << ev.N.at(j-1) << " ; " << ev.h.at(j-1) << " ; " << ev.gamma.at(j-1) << endl;
    }

    cout << "####################################" << endl;
    cout << "####################################" << endl;
    cout << endl;

    return ev;
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
exp_variog experimental_variogram_memory_optimization(const vector<double> & values,
                                  const vector<double> & coord_x,
                                  const vector<double> & coord_y,
                                  const vector<double> & coord_z,
                                  const uint n_points)
{


    exp_variog ev;

//    const unsigned int dim_dati = values.size();

//    vector<double> mat_variog (dim_dati*dim_dati);
//    vector<double> mat_distance (dim_dati*dim_dati);

//    uint dim = values.size()*(values.size()-1)/2;

//    vector<double> variog(dim);
//    vector<double> dist(dim);

    //cout<<"grandezza matrice: "<<values.size()<<endl;

    double min_dist =  DBL_MAX;
    double max_dist = -DBL_MAX;

//    int count=0;
    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = i+1; j < values.size(); j++)
        {
            //mat_variog[i*dim_dati+j]=
//            double mv = (values[i]-values[j])*(values[i]-values[j])/2;

            //mat_distance[i*dim_dati+j]=
            double md = sqrt((coord_x[i]-coord_x[j])*(coord_x[i]-coord_x[j])+
                                            (coord_y[i]-coord_y[j])*(coord_y[i]-coord_y[j]) +
                                            (coord_z[i]-coord_z[j])*(coord_z[i]-coord_z[j]));

            if(md<1) md=0;
            //se la distanza tra due punti è inferiore a 1 metro allora
            //i punti sono considerati a distanza 0

//            if(mv<0.0001) mv=0.0001;

            if (md < min_dist) min_dist = md;
            if (md > max_dist) max_dist = md;

//            if(i<j)
//            {
//                variog[count]=mv;
//                dist[count]=md;
//                count+=1;
//            }
        }
    }


    // VISUALIZZAZIONE MATRICI DELLE DISTANZE E DI COVARIANZA//
    /*
 cout<<endl;
 cout<<"#############################"<<endl;
 cout<<"DISTANZE TRA COPPIE DI PUNTI "<<dist.size()<<endl;
 cout<<"#############################"<<endl;
 for(unsigned int i = 0; i < dist.size(); i++)
 {cout<<dist[i]<<" , ";}
 cout<<endl;
 cout<<endl;
 cout<<"###########################################"<<endl;
 cout<<"COVARIANZA/VARIOGRAMMA TRA COPPIE DI PUNTI "<< variog.size()<<endl;
 cout<<"###########################################"<<endl;
 for(unsigned int i = 0; i < variog.size(); i++)
 {cout<<variog[i]<<" , ";}
 cout<<endl;

// per comunicare con R devo stare attenta agli e-005, che ho risolto mettendo dei threshold

 cout<<endl;
 cout<<"########"<<endl;
 cout<<" Gamma"<<endl;
 cout<<"########"<<endl;
 for(unsigned int i = 0; i < values.size(); i++)
 {
     for(unsigned int j = 0; j < values.size(); j++)
     {
         if(j==0) cout<<endl;
         cout<<mat_variog[i][j]<<"  ";
     }
 }
 cout<<endl;
 cout<<endl;
 cout<<"########"<<endl;
 cout<<"Distance"<<endl;
 cout<<"########"<<endl;
 for(unsigned int i = 0; i < values.size(); i++)
 {
     for(unsigned int j = 0; j < values.size(); j++)
     {
         if(j==0) cout<<endl;
         cout<<mat_distance[i][j]<<"  ";
     }
 }
 cout<<endl;
*/


    // VARIOGRAMMA SPERIMENTALE

    // raggruppiamo i punti sul variogramma in modo da avere 15 punti (distanza;gamma)

    double tolerance = ((max_dist - min_dist) / (n_points-1))/2;

//    std::cout << "Tolerance: " << tolerance << std::endl;

    //cout<<"tolerance: "<<tolerance<<endl;
    //se tolerance fosse diverso man mano che le distanze aumentano
    //diventerebbe un vettore lungo 15-1

//    vector<double> seq(16);
    ev.h.resize(n_points+1);
    ev.h.at(0)=0;

    for(unsigned int j = 1; j < ev.h.size(); j++)
    {
        ev.h.at(j)=ev.h.at(j-1)+2*tolerance;
        //cout<<"SEQ: "<<seq[j]<<endl;
    }

//    vector<double> e_variog_discretized(15);
//    vector<uint> N_h(15);
    ev.N.resize(n_points, 0.0);
    ev.gamma.resize(n_points);

    cout<<endl;

    std::vector<double> sum (ev.h.size(), 0.0);

#pragma omp parallel for
    for(unsigned int row = 0; row < values.size(); row++)
    {

        for(unsigned int col = row+1; col < values.size(); col++)
        {
            double md = sqrt((coord_x.at(row)-coord_x.at(col))*(coord_x.at(row)-coord_x.at(col))+
                             (coord_y.at(row)-coord_y.at(col))*(coord_y.at(row)-coord_y.at(col)) +
                             (coord_z.at(row)-coord_z.at(col))*(coord_z.at(row)-coord_z.at(col)));

            if(md<1) md=0;

            double mv = (values.at(row)-values.at(col))*(values.at(row)-values.at(col))/2;
            if(mv<0.0001) mv=0.0001;

            for(unsigned int j = 1; j < ev.h.size(); j++)
            {
                if(md >= (ev.h.at(j-1)-tolerance) && md < (ev.h.at(j)-tolerance))
                {
#pragma omp atomic
                    ev.N.at(j-1) += 1;
#pragma omp atomic
                    sum.at(j-1) += mv;
                    break;
                }
            }
        }
    }

    cout<<endl;
    cout<<"####################################"<<endl;
    cout<<"###### EXPERIMENTAL VARIOGRAM ######"<<endl;
    cout<<"####################################"<<endl;

    for(unsigned int j = 1; j < ev.h.size(); j++)
    {
        if (ev.N.at(j-1)>0)
            ev.gamma.at(j-1) = sum.at(j-1) / ev.N.at(j-1);
        else
            ev.gamma.at(j-1)=0;

        cout<<ev.N.at(j-1) <<" ; "<<ev.h.at(j-1)<<" ; "<<ev.gamma.at(j-1)<<endl;
    }

    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    return ev;
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
exp_variog clean_experimental_variogram (const exp_variog &ev, const uint min_npoints)
{
    double c=0, b=0;
    uint ntot=0;

    exp_variog clean_ev;

    for(unsigned int l = 0; l < ev.N.size(); l++)
    {
        if(l==0)  //NUGGET
        {
           clean_ev.N.push_back(ev.N[l]);
           clean_ev.h.push_back(ev.h[l]);
           clean_ev.gamma.push_back(ev.gamma[l]);
        }
        else
        {
            ntot = ntot + ev.N[l];

            if(ntot<min_npoints)
            {
                c = c + ev.gamma[l]*ev.N[l];
                b = b + ev.h[l]*ev.N[l];
            }
            else
            {
                clean_ev.N.push_back(ntot);
                //clean_ev.h.push_back(ev.h[l]);
                clean_ev.h.push_back((b + ev.h[l]*ev.N[l]) / ntot);
                clean_ev.gamma.push_back((c + ev.gamma[l]*ev.N[l]) / ntot);
                ntot = 0;
                c = 0;
                b = 0;
            }
        }
    }


    cout<<endl;
    cout<<"##############################################"<<endl;
    cout<<"###### EXPERIMENTAL VARIOGRAM (cleaned) ######"<<endl;
    cout<<"##############################################"<<endl;
    for(uint j=0;j<clean_ev.N.size();j++)
    cout<<clean_ev.N[j] <<" ; "<<clean_ev.h[j]<<" ; "<<clean_ev.gamma[j]<<endl;
    cout<<"##############################################"<<endl;
    cout<<"##############################################"<<endl;
    cout<<endl;

    return clean_ev;
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
exp_variog experimental_variogram_with_variable_lag(const vector<double> & values,
                                                    const vector<double> & coord_x,
                                                    const vector<double> & coord_y,
                                                    const vector<double> & coord_z,
                                                    const double & percent)
{


    exp_variog ev;

    const unsigned int dim_dati = values.size();

    vector<double> mat_variog (dim_dati*dim_dati);
    vector<double> mat_distance (dim_dati*dim_dati);

    int dim = values.size()*(values.size()-1)/2;

    vector<double> variog(dim);
    vector<double> dist(dim);

    //cout<<"grandezza matrice: "<<values.size()<<endl;

    int count=0;
    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = 0; j < values.size(); j++)
        {
            mat_variog[i*dim_dati+j]=(values[i]-values[j])*(values[i]-values[j])/2;

            mat_distance[i*dim_dati+j]=sqrt((coord_x[i]-coord_x[j])*(coord_x[i]-coord_x[j])+
                                            (coord_y[i]-coord_y[j])*(coord_y[i]-coord_y[j]) +
                                            (coord_z[i]-coord_z[j])*(coord_z[i]-coord_z[j]));

            if(mat_distance[i*dim_dati+j]<1)mat_distance[i*dim_dati+j]=0;
            //se la distanza tra due punti è inferiore a 1 metro allora
            //i punti sono considerati a distanza 0

            if(mat_variog[i*dim_dati+j]<0.0001)mat_variog[i*dim_dati+j]=0.0001;

            if(i<j)
            {
                variog[count]=mat_variog[i*dim_dati+j];
                dist[count]=mat_distance[i*dim_dati+j];
                count+=1;
            }
        }
    }

    // VARIOGRAMMA SPERIMENTALE

    // raggruppiamo i punti sul variogramma in modo da avere 15 punti (distanza;gamma)

    double tolerance = ((* max_element(dist.begin(),dist.end()) -
                         * min_element(dist.begin(),dist.end()))
                        /(15-1))/2;

     //cout<<"tolerance: "<<tolerance<<endl;

    vector<double> tol(15);

    tol[0]=tolerance/4;

     //cout<<"tolerance/2: "<<tol[0]<<endl;

    for(uint i=1;i<tol.size(); i++)
    {
        tol[i] = tol[i-1] * (1+percent/100 + i*0.0125);
        //cout<<"tol[ "<<i<<" ]"<<tol[i]<<endl;
    }


    //se tolerance fosse diverso man mano che le distanze aumentano
    //diventerebbe un vettore lungo 15-1

    vector<double> seq(16);
    seq[0]=0;
    seq[15]=* max_element(dist.begin(),dist.end());

    for(unsigned int j = 1; j < (seq.size()-1); j++)
    {
        seq[j]=seq[j-1]+ tol[j-1] + tol[j];

        if(seq[j]>* max_element(dist.begin(),dist.end()))
            seq[j] = * max_element(dist.begin(),dist.end());
        //cout<<"SEQ: "<<seq[j]<<endl;
    }

    // PROPOSTA MARINO: il primo lag invece che essere a 0 è ad h/2
    //seq[0]=seq[1]/2;

    vector<double> e_variog_discretized(15);
    vector<uint> N_h(15);
    cout<<endl;
    cout<<"####################################"<<endl;
    cout<<"###### EXPERIMENTAL VARIOGRAM ######"<<endl;
    cout<<"####################################"<<endl;
    for(unsigned int j = 1; j < seq.size(); j++)
    {
        vector<double> variog_discretized;
        N_h[j-1]=0;

        for(unsigned int i = 0; i < dist.size(); i++)
        {
            if(j==seq.size()-1)
            {
                //cout<<"dist  "<<i<<"  "<<dist[i]<<" ; "<<endl;
                if(dist[i] >= (seq[j-1]-tol[j-1]) & dist[i] <= seq.at(seq.size()-1))
                {
                    //cout<<"Da "<<(seq[j-1]-tol[j-1])<<" a "<<(seq[j-1]+tol[j-1])<<endl;
                    N_h[j-1]+=1;
                    variog_discretized.push_back(variog[i]);
                }
            }

            else
            {
                if(dist[i] >= (seq[j-1]-tol[j-1]) & dist[i] < (seq[j-1]+tol[j-1]))
                {
                    //cout<<"Da "<<(seq[j-1]-tol[j-1])<<" a "<<(seq[j-1]+tol[j-1])<<endl;
                    N_h[j-1]+=1;
                    variog_discretized.push_back(variog[i]);
                }
            }

        }

        if (variog_discretized.size()>0)
            e_variog_discretized[j-1] = mean(variog_discretized);
        else
            e_variog_discretized[j-1]=0;

        cout<<N_h[j-1] <<" ; "<<seq[j-1]<<" ; "<<e_variog_discretized[j-1]<<endl;
    }
    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    ev.N = N_h;
    ev.h = seq;
    ev.gamma = e_variog_discretized;

    return ev;
}


// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////



// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
// //////////////////////////////////////////////////////////////////////////////////////////////////////////////////
GEOSTATS_INLINE
exp_variog experimental_variogram_with_variable_lag_setSeq(const vector<double> & values,
                                                           const vector<double> & coord_x,
                                                           const vector<double> & coord_y,
                                                           const vector<double> & coord_z,
                                                           const double & percent,
                                                           const uint & setSeq)
{


    exp_variog ev;

    const unsigned int dim_dati = values.size();

    vector<double> mat_variog (dim_dati*dim_dati);
    vector<double> mat_distance (dim_dati*dim_dati);

    int dim = values.size()*(values.size()-1)/2;

    vector<double> variog(dim);
    vector<double> dist(dim);

    //cout<<"grandezza matrice: "<<values.size()<<endl;

    int count=0;
    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = 0; j < values.size(); j++)
        {
            mat_variog[i*dim_dati+j]=(values[i]-values[j])*(values[i]-values[j])/2;

            mat_distance[i*dim_dati+j]=sqrt((coord_x[i]-coord_x[j])*(coord_x[i]-coord_x[j])+
                                            (coord_y[i]-coord_y[j])*(coord_y[i]-coord_y[j]) +
                                            (coord_z[i]-coord_z[j])*(coord_z[i]-coord_z[j]));

            if(mat_distance[i*dim_dati+j]<1)mat_distance[i*dim_dati+j]=0;
            //se la distanza tra due punti è inferiore a 1 metro allora
            //i punti sono considerati a distanza 0

            if(mat_variog[i*dim_dati+j]<0.0001)mat_variog[i*dim_dati+j]=0.0001;

            if(i<j)
            {
                variog[count]=mat_variog[i*dim_dati+j];
                dist[count]=mat_distance[i*dim_dati+j];
                count+=1;
            }
        }
    }

    // VARIOGRAMMA SPERIMENTALE

    // raggruppiamo i punti sul variogramma in modo da avere setSeq punti (distanza;gamma)

    double tolerance = ((* max_element(dist.begin(),dist.end()) -
                         * min_element(dist.begin(),dist.end()))
                        /(setSeq-1))/2;

     //cout<<"tolerance: "<<tolerance<<endl;

    vector<double> tol(setSeq);

    tol[0]=tolerance/2;

     //cout<<"tolerance/2: "<<tol[0]<<endl;

    for(uint i=1;i<tol.size(); i++)
    {
        tol[i] = tol[i-1] * (1+percent/100 + i*0.0125);
        //cout<<"tol[ "<<i<<" ]"<<tol[i]<<endl;
    }

    vector<double> seq(setSeq+1);
    seq[0]=0;
    seq[setSeq]=* max_element(dist.begin(),dist.end());

    for(unsigned int j = 1; j < (seq.size()-1); j++)
    {
        seq[j]=seq[j-1]+ tol[j-1] + tol[j];

        if(seq[j]>* max_element(dist.begin(),dist.end()))
            seq[j] = * max_element(dist.begin(),dist.end());
        //cout<<"SEQ: "<<seq[j]<<endl;
    }

    // PROPOSTA MARINO: il primo lag invece che essere a 0 è ad h/2
    //seq[0]=seq[1]/2;

    vector<double> e_variog_discretized(setSeq);
    vector<uint> N_h(setSeq);
    cout<<endl;
    cout<<"####################################"<<endl;
    cout<<"###### EXPERIMENTAL VARIOGRAM ######"<<endl;
    cout<<"####################################"<<endl;
    for(unsigned int j = 1; j < seq.size(); j++)
    {
        vector<double> variog_discretized;
        N_h[j-1]=0;

        for(unsigned int i = 0; i < dist.size(); i++)
        {
            if(j==seq.size()-1)
            {
                //cout<<"dist  "<<i<<"  "<<dist[i]<<" ; "<<endl;
                if(dist[i] >= (seq[j-1]-tol[j-1]) & dist[i] <= seq.at(seq.size()-1))
                {
                    //cout<<"Da "<<(seq[j-1]-tol[j-1])<<" a "<<(seq[j-1]+tol[j-1])<<endl;
                    N_h[j-1]+=1;
                    variog_discretized.push_back(variog[i]);
                }
            }

            else
            {
                if(dist[i] >= (seq[j-1]-tol[j-1]) & dist[i] < (seq[j-1]+tol[j-1]))
                {
                    //cout<<"Da "<<(seq[j-1]-tol[j-1])<<" a "<<(seq[j-1]+tol[j-1])<<endl;
                    N_h[j-1]+=1;
                    variog_discretized.push_back(variog[i]);
                }
            }

        }

        if (variog_discretized.size()>0)
            e_variog_discretized[j-1] = mean(variog_discretized);
        else
            e_variog_discretized[j-1]=0;

        cout<<N_h[j-1] <<" ; "<<seq[j-1]<<" ; "<<e_variog_discretized[j-1]<<endl;
    }
    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    ev.N = N_h;
    ev.h = seq;
    ev.gamma = e_variog_discretized;

    return ev;
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////




// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
exp_variog experimental_variogram_with_variable_lag_geodetic_distance(const vector<double> & values,
                                                                      const double & percent,
                                                                      const vector<double> &geodetic_distance)

{
    exp_variog ev;

    int dim = values.size()*(values.size()-1)/2;
    vector<double> variog(dim);

    int count=0;
    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = 0; j < i; j++)
        {
            variog[count]=(values[i]-values[j])*(values[i]-values[j])/2;

            if(variog[count]<0.0001)
                variog[count]=0.0001;

            count+=1;
        }
    }

    /*int count=0;
    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = 0; j < values.size(); j++)
        {
            mat_variog[i*dim_dati+j]=(values[i]-values[j])*(values[i]-values[j])/2;

            if(mat_variog[i*dim_dati+j]<0.0001)mat_variog[i*dim_dati+j]=0.0001;

            if(j<i)
            {
                variog[count]=mat_variog[i*dim_dati+j];
                count+=1;
            }
        }
    }*/


    // VARIOGRAMMA SPERIMENTALE

    // raggruppiamo i punti sul variogramma in modo da avere 15 punti (distanza;gamma)

    double tolerance = ((* max_element(geodetic_distance.begin(),geodetic_distance.end()) -
                         * min_element(geodetic_distance.begin(),geodetic_distance.end()))
                        /(15-1))/2;

    //cout<<"tolerance: "<<tolerance<<endl;

    vector<double> tol(15);

    tol[0]=tolerance/4;

    for(uint i=1;i<tol.size(); i++)
    {
        tol[i] = tol[i-1] * (1+percent/100 + i*0.0125);
        //cout<<"tol["<<i<<"] = "<<tol[i]<<" ; ";
    }


    vector<double> seq(16);
    seq[0]=0;
    seq[15]=* max_element(geodetic_distance.begin(),geodetic_distance.end());

    for(unsigned int j = 1; j < (seq.size()-1); j++)
    {
        seq[j]=seq[j-1]+ tol[j-1] + tol[j];

        if(seq[j]>* max_element(geodetic_distance.begin(),geodetic_distance.end()))
            seq[j] = * max_element(geodetic_distance.begin(),geodetic_distance.end());
    }

    // PROPOSTA MARINO: il primo lag invece che essere a 0 è ad h/2
    // seq[0]=seq[1]/2;

    vector<double> e_variog_discretized(15);
    vector<uint> N_h(15);
    cout<<endl;
    cout<<"####################################"<<endl;
    cout<<"###### EXPERIMENTAL VARIOGRAM ######"<<endl;
    cout<<"####################################"<<endl;
    for(unsigned int j = 1; j < seq.size(); j++)
    {
        vector<double> variog_discretized;
        N_h[j-1]=0;

        for(unsigned int i = 0; i < geodetic_distance.size(); i++)
        {
            if(j==seq.size()-1)
            {
                if(geodetic_distance[i] >= (seq[j-1]-tol[j-1]) & geodetic_distance[i] <= seq.at(seq.size()-1))
                {
                    N_h[j-1]+=1;
                    variog_discretized.push_back(variog[i]);
                }
            }

            else
            {
                if(geodetic_distance[i] >= (seq[j-1]-tol[j-1]) & geodetic_distance[i] < (seq[j-1]+tol[j-1]))
                {
                    N_h[j-1]+=1;
                    variog_discretized.push_back(variog[i]);
                }
            }

        }

        if (variog_discretized.size()>0)
            e_variog_discretized[j-1] = mean(variog_discretized);
        else
            e_variog_discretized[j-1]=0;

        cout<<N_h[j-1] <<" ; "<<seq[j-1]<<" ; "<<e_variog_discretized[j-1]<<endl;
    }
    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    ev.N = N_h;
    ev.h = seq;
    ev.gamma = e_variog_discretized;

    return ev;
}


// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////


GEOSTATS_INLINE
dir_exp_variog directional_experimental_variogram_2D(const vector<double> & values,
                                              const vector<double> & coord_x,
                                              const vector<double> & coord_y,
                                              //const vector<double> & coord_z,
                                              uint n_directions,      // n_directions between 0 and 180 degree
                                              const double & degree_step, const double & degree_tolerance)
{

    uint is_n_direction=0;    // parametro da modificare nel caso si voglia usare n_directions (=1) oppure degree_step e degree_tolerance (=0)

    dir_exp_variog dev;

    uint DD=2;

    const unsigned int dim_dati = values.size();

    vector<double> mat_variog (dim_dati*dim_dati);
    vector<double> mat_distance (dim_dati*dim_dati);

    vector<vector<double>> mat_directions;
    mat_directions.resize(DD,vector<double>(dim_dati*dim_dati));
    vector<double> mat_directions_degree (dim_dati*dim_dati);
    //vector<uint> mat_directions_class (dim_dati*dim_dati);  // i valori di mat_directions_class potranno essere da 0 a (n_directions-1)

    int dim = values.size()*(values.size()-1)/2;

    vector<double> variog;
    vector<double> dist;

    vector<uint> dir_class(dim);     // i valori di dir potranno essere da 0 a (n_directions-1)


    vector<double> seq;

    if(is_n_direction==1)
    {
        seq.resize(n_directions+1);
        seq[0]=0;
        seq[n_directions]=180;
         for (uint i=1;i<seq.size()-1;i++)
         {
             seq[i] = seq[i-1] + 180 / n_directions ;
         }
    }

    else
    {
        n_directions = 180/degree_step;
        seq.resize(n_directions+1);

        seq[0]=0;
        for(uint i=1; i<seq.size();i++)
        {
            seq[i]= seq[i-1]+degree_step;
            //cout<<seq[i]<<endl;
        }
    }

    int pair_idx = 0;

    for(unsigned int i = 0; i < values.size(); i++)
    {
        for(unsigned int j = 0; j < values.size(); j++)
        {
            mat_variog.at(i*dim_dati+j)=(values.at(i)-values.at(j))*(values.at(i)-values.at(j))/2;

            mat_distance.at(i*dim_dati+j)=sqrt(pow((coord_x.at(i)-coord_x.at(j)),2)+
                                            pow((coord_y.at(i)-coord_y.at(j)),2)
                                            //+pow((coord_z[i]-coord_z[j]),2)
                                            );

            if(mat_distance.at(i*dim_dati+j)>1)
            {
                mat_directions.at(0).at(i*dim_dati+j) = (coord_x.at(i)-coord_x.at(j)) / mat_distance.at(i*dim_dati+j);    // ##########################################################
                mat_directions.at(1).at(i*dim_dati+j) = (coord_y.at(i)-coord_y.at(j)) / mat_distance.at(i*dim_dati+j);    // ##########################################################
                //mat_directions.at(2)[i*dim_dati+j] = (coord_z[i]-coord_z[j]) / mat_distance[i*dim_dati+j];    // ##########################################################

                double norma = pow(mat_directions.at(0).at(i*dim_dati+j),2)
                               + pow(mat_directions.at(1).at(i*dim_dati+j),2)
                               //+ pow(mat_directions.at(2).at(i*dim_dati+j),2)
                               ; // in teoria dovrebbe venire uno visto che il vettore viene normalizzato

                double coseno = ( (mat_directions.at(0).at(i*dim_dati+j) * 1) +
                                  (mat_directions.at(1).at(i*dim_dati+j) * 0)
                                  //+(mat_directions.at(2).at(i*dim_dati+j) * 0)
                                  )
                        / ( 1 * std::sqrt(norma));

               // mat_directions_degree[i*dim_dati+j]= acos(coseno) * 180 / M_PI ;
                mat_directions_degree.at(i*dim_dati+j)= 90 - (atan2((mat_directions.at(1).at(i*dim_dati+j)), (mat_directions.at(0).at(i*dim_dati+j)) ) * 180 / M_PI) ;


                //cout<<"l'angolo di "<<i*dim_dati+j<<" = "<<mat_directions_degree[i*dim_dati+j]<<endl;
            }


            if(mat_distance.at(i*dim_dati+j)<1)
            //se la distanza tra due punti è inferiore a 1 metro allora
            //i punti sono considerati a distanza 0
            {
              mat_distance.at(i*dim_dati+j)=0;
              mat_directions_degree.at(i*dim_dati+j)=0;
            }

            if(mat_variog.at(i*dim_dati+j)<0.0001) mat_variog.at(i*dim_dati+j)=0.0001;

            if(i<j)
            {
                variog.push_back(mat_variog.at(i*dim_dati+j));
                dist.push_back(mat_distance.at(i*dim_dati+j));

                dir_class.at(pair_idx) = 0; // default

                if(is_n_direction==1)
                {
                    for(uint k=0; k<seq.size()-1;k++)
                    {
                        if(mat_directions_degree.at(i*dim_dati+j)>seq.at(k) && mat_directions_degree.at(i*dim_dati+j)< seq.at(k+1))
                        {
                            dir_class.at(pair_idx) = k;
                            break;
                        }
                    }
                }

                if(is_n_direction==0)
                {
                    for(uint k=0; k<seq.size();k++)
                    {
                        if(k==0 || k==seq.size()-1)
                        {
                            if(mat_directions_degree.at(i*dim_dati+j)>seq.at(k)-degree_tolerance && mat_directions_degree.at(i*dim_dati+j)< seq.at(k)+degree_tolerance)
                            {
                                dir_class.at(pair_idx) = 0;
                            }
                        }

                        else
                        {
                            if(mat_directions_degree.at(i*dim_dati+j) > seq.at(k) - degree_tolerance && mat_directions_degree.at(i*dim_dati+j) < seq.at(k) + degree_tolerance)
                            {
                                dir_class.at(pair_idx) = k;
                            }
                        }
                    }
                }

                pair_idx++;
            }
        }
    }

    /*
    for(uint i=0;i<variog.size();i++)
    {
        cout<<"i..."<<i<<" of "<<variog.size()<<"...variog..."<<variog[i]<<"...dist..."<<dist[i]<<"...dir class..."<<dir_class[i]<<endl;
    }
    */

    vector<vector<double>> dir_e_variog_discretized;
    dir_e_variog_discretized.resize(n_directions,vector<double>(15));

    vector<vector<uint>> N_h_dir;
    N_h_dir.resize(n_directions,vector<uint>(15));

    vector<vector<double>> seq_dir;
    seq_dir.resize(n_directions,vector<double>(16));

    mat_variog.clear();
    mat_directions.clear();
    mat_variog.clear();


    for(uint k=0; k< n_directions; k++)
    {
        vector<double> dist_k;
        vector<double> variog_k;

        for(uint i = 0; i < dist.size(); i++)
        {
            if(dir_class.at(i)==k)
            {
                //cout<<"Class..."<<dir_class[i]<<"..."<<i<<endl;
                dist_k.push_back(dist.at(i));
                variog_k.push_back(variog.at(i));
            }
        }

        if(dist_k.size()<10)
        {
            cout<<"Not enough pairs of points available for direction "<<k<<"...size..."<<dist_k.size()<<endl;

            for(uint j=0;j<15;j++)
            {
                seq_dir.at(k).at(j) = 9999;
                N_h_dir.at(k).at(j) = 9999;
                dir_e_variog_discretized.at(k).at(j) = 9999;
            }
        }

        else
        {
            double tolerance = ((* max_element(dist_k.begin(),dist_k.end()) -
                                 * min_element(dist_k.begin(),dist_k.end()))
                                /(15-1))/2;

            seq_dir.at(k).at(0) = 0;

            for(unsigned int j = 1; j < seq_dir.at(k).size(); j++)
            {
                seq_dir.at(k).at(j) = seq_dir.at(k).at(j-1) + 2*tolerance;
            }

            cout<<endl;
            cout<<"################################################"<<endl;
            cout<<"###### DIRECTIONAL EXPERIMENTAL VARIOGRAM ######"<<endl;
            if(is_n_direction==1)
                cout<<"########### Direction: "<<seq.at(k)<<" - "<<seq.at(k+1)<<" ###########"<<endl;
            else
                cout<<"########### Direction: "<<seq.at(k)<<" +/- "<<degree_tolerance<<" ############"<<endl;
            cout<<"################################################"<<endl;

            for(unsigned int j = 1; j < seq_dir.at(k).size(); j++)
            {
                vector<double> variog_discretized;
                N_h_dir.at(k).at(j-1) = 0;

                for(unsigned int i = 0; i < dist_k.size(); i++)
                {
                    if(dist_k.at(i) >= (seq_dir.at(k).at(j-1) - tolerance) & dist_k.at(i) < (seq_dir.at(k).at(j) - tolerance))
                    {
                        N_h_dir.at(k).at(j-1)+=1;
                        variog_discretized.push_back(variog_k.at(i));
                    }
                }
                //dir_e_variog_discretized.at(k).at(j-1) = mean(variog_discretized);
                if (variog_discretized.size()>0)
                    dir_e_variog_discretized.at(k).at(j-1) = mean(variog_discretized);
                else
                    dir_e_variog_discretized.at(k).at(j-1)=0;

                cout<<N_h_dir.at(k).at(j-1) <<" ; "<<seq_dir.at(k).at(j-1)<<" ; "<<dir_e_variog_discretized.at(k).at(j-1)<<endl;
            }
            cout<<"####################################"<<endl;
            cout<<"####################################"<<endl;
            cout<<endl;
        }


    }

    // sarebbe carino farci un clean dei nan quando il codice funzionerà (per i problemi di memoria??)

    dev.N = N_h_dir;
    dev.h = seq_dir;
    dev.gamma = dir_e_variog_discretized;


    dist.clear();

    return dev;
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
//variogram fit_variogram(const vector<double> & vario, const vector<double> & h)
variogram fit_variogram(const exp_variog & ev)
{
    const double default_range_precision = 100.0;
    const double default_gradient_weight = 0.0;
    return fit_variogram3(ev, default_range_precision, default_gradient_weight);
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////


GEOSTATS_INLINE
variogram fit_variogram2(const exp_variog &ev)
{
    const double default_range_precision = 100.0;
    const double default_gradient_weight = 0.5;
    return fit_variogram3(ev, default_range_precision, default_gradient_weight);
}


// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////

GEOSTATS_INLINE
variogram fit_variogram3(const exp_variog &ev, const double &range_precision, const double &gradient_weight)
{
    (void)range_precision;

    const vector<FitPoint> points = build_fit_points(ev);
    const double total_sill = kTargetTotalSill;
    const double effective_gradient_weight = std::max(0.0, gradient_weight);

    std::mt19937 rng(5489u);
    CandidateFit best_fit;

    for (uint structure_count = 1; structure_count <= kMaxNestedStructures; ++structure_count)
    {
        const vector<vector<string>> type_combinations = build_type_combinations(structure_count);
        for (size_t combo_index = 0; combo_index < type_combinations.size(); ++combo_index)
        {
            CandidateFit candidate = fit_type_combination(type_combinations.at(combo_index),
                                                          points,
                                                          total_sill,
                                                          effective_gradient_weight,
                                                          rng);

            if (!candidate.valid)
                continue;

            if (!best_fit.valid || candidate.score < best_fit.score)
                best_fit = candidate;
        }
    }

    if (!best_fit.valid)
        throw std::runtime_error("fit_variogram3: no valid nested variogram candidate found; fallback disabled");

    best_fit.model.sync_legacy_fields();
    print_fitted_variogram(best_fit.model, best_fit.objective, best_fit.score);
    return best_fit.model;
}

GEOSTATS_INLINE
variogram fit_variogram3(const exp_variog &ev, const double &range_precision)
{
    const double default_gradient_weight = 1.0;
    return fit_variogram3(ev, range_precision, default_gradient_weight);
}

GEOSTATS_INLINE
variogram fit_variogram_nested_auto(const exp_variog &ev,
                                    const double &range_precision,
                                    const double &nugget_precision,
                                    bool is_print,
                                    const uint nested_structure_count)
{
    (void)range_precision;
    (void)nugget_precision;
    const double gradient_weight = 1.0;
    CandidateFit best = fit_nested_constrained(ev,
                                               gradient_weight,
                                               false,
                                               variogram_type::SPHERIC,
                                               false,
                                               0.0,
                                               nested_structure_count);
    if (is_print)
        print_fitted_variogram(best.model, best.objective, best.score);

    return best.model;
}

GEOSTATS_INLINE
variogram fit_variogram_nested_fixed_model(const exp_variog &ev,
                                           const double &range_precision,
                                           const double &nugget_precision,
                                           variogram_type model_type,
                                           bool is_print,
                                           const uint nested_structure_count)
{
    (void)range_precision;
    (void)nugget_precision;
    const double gradient_weight = 1.0;
    CandidateFit best = fit_nested_constrained(ev,
                                               gradient_weight,
                                               true,
                                               model_type,
                                               false,
                                               0.0,
                                               nested_structure_count);
    if (is_print)
        print_fitted_variogram(best.model, best.objective, best.score);

    return best.model;
}

GEOSTATS_INLINE
variogram fit_variogram_nested_fixed_nugget(const exp_variog &ev,
                                            const double &range_precision,
                                            const double &nugget,
                                            bool is_print,
                                            const uint nested_structure_count)
{
    (void)range_precision;
    if (!std::isfinite(nugget) || nugget < 0.0)
        throw std::runtime_error("Invalid fixed nugget: value must be finite and >= 0");

    CandidateFit best = fit_nested_constrained(ev,
                                               1.0,
                                               false,
                                               variogram_type::SPHERIC,
                                               true,
                                               nugget,
                                               nested_structure_count);
    if (is_print)
        print_fitted_variogram(best.model, best.objective, best.score);

    return best.model;
}

GEOSTATS_INLINE
variogram fit_variogram_nested_fixed_model_nugget(const exp_variog &ev,
                                                  const double &range_precision,
                                                  variogram_type model_type,
                                                  const double &nugget,
                                                  bool is_print,
                                                  const uint nested_structure_count)
{
    (void)range_precision;
    if (!std::isfinite(nugget) || nugget < 0.0)
        throw std::runtime_error("Invalid fixed nugget: value must be finite and >= 0");

    CandidateFit best = fit_nested_constrained(ev,
                                               1.0,
                                               true,
                                               model_type,
                                               true,
                                               nugget,
                                               nested_structure_count);
    if (is_print)
        print_fitted_variogram(best.model, best.objective, best.score);

    return best.model;
}

GEOSTATS_INLINE
vector<variogram> fit_directional_variogram_nested_fixed_model_nugget(const std::vector<exp_variog> &dev,
                                                                       const std::vector<double> &directions,
                                                                       const double &range_precision,
                                                                       variogram_type model_type,
                                                                       const double &nugget,
                                                                       bool is_print,
                                                                       const uint nested_structure_count)
{
    if (dev.size() != directions.size())
        throw std::runtime_error("Directional fitting error: dev and directions size mismatch");
    if (nested_structure_count < 1 || nested_structure_count > kMaxNestedStructures)
        throw std::runtime_error("Directional fitting error: nested structure count must be in [1, " + std::to_string(kMaxNestedStructures) + "]");

    vector<variogram> output(dev.size());
    for (size_t i = 0; i < dev.size(); ++i)
    {
        if (is_direction_disabled(dev.at(i)))
        {
            output.at(i).nugget = 9999;
            output.at(i).sill = 9999;
            output.at(i).set_range(9999);
            output.at(i).type = "none";
            continue;
        }

        output.at(i) = fit_variogram_nested_fixed_model_nugget(dev.at(i),
                                                                range_precision,
                                                                model_type,
                                                                nugget,
                                                                is_print,
                                                                nested_structure_count);
        output.at(i).set_azimuth(directions.at(i));
    }

    return output;
}

GEOSTATS_INLINE
vector<variogram> fit_directional_variogram_nested_fixed_nugget(const std::vector<exp_variog> &dev,
                                                                const std::vector<double> &directions,
                                                                const double &degree_tolerance,
                                                                const double &range_precision,
                                                                const double &nugget,
                                                                bool is_print,
                                                                const uint nested_structure_count)
{
    (void)degree_tolerance;

    if (dev.size() != directions.size())
        throw std::runtime_error("Directional fitting error: dev and directions size mismatch");
    if (nested_structure_count < 1 || nested_structure_count > kMaxNestedStructures)
        throw std::runtime_error("Directional fitting error: nested structure count must be in [1, " + std::to_string(kMaxNestedStructures) + "]");

    vector<variogram> output(dev.size());
    for (size_t i = 0; i < dev.size(); ++i)
    {
        if (is_direction_disabled(dev.at(i)))
        {
            output.at(i).nugget = 9999;
            output.at(i).sill = 9999;
            output.at(i).set_range(9999);
            output.at(i).type = "none";
            continue;
        }

        output.at(i) = fit_variogram_nested_fixed_nugget(dev.at(i),
                                                         range_precision,
                                                         nugget,
                                                         is_print,
                                                         nested_structure_count);
        output.at(i).set_azimuth(directions.at(i));
    }

    return output;
}

GEOSTATS_INLINE
vector<variogram> fit_directional_variogram_nested_model_weighted(const std::vector<exp_variog> &dev,
                                                                  const std::vector<double> &directions,
                                                                  const double &degree_tolerance,
                                                                  const double &range_precision,
                                                                  const double &nugget_precision,
                                                                  variogram_type model_type,
                                                                  const std::vector<double> &weight,
                                                                  bool is_print,
                                                                  const uint nested_structure_count)
{
    (void)degree_tolerance;
    (void)nugget_precision;

    if (dev.size() != directions.size())
        throw std::runtime_error("Directional fitting error: dev and directions size mismatch");
    if (weight.size() != dev.size())
        throw std::runtime_error("Directional fitting error: weight and dev size mismatch");
    if (nested_structure_count < 1 || nested_structure_count > kMaxNestedStructures)
        throw std::runtime_error("Directional fitting error: nested structure count must be in [1, " + std::to_string(kMaxNestedStructures) + "]");

    vector<variogram> first_pass(dev.size());
    vector<bool> enabled(dev.size(), false);

    for (size_t i = 0; i < dev.size(); ++i)
    {
        if (is_direction_disabled(dev.at(i)))
            continue;

        first_pass.at(i) = fit_variogram_nested_fixed_model(dev.at(i),
                                                            range_precision,
                                                            nugget_precision,
                                                            model_type,
                                                            is_print,
                                                            nested_structure_count);
        enabled.at(i) = true;
    }

    const double shared_nugget = weighted_average_nugget(first_pass, enabled, weight);
    return fit_directional_variogram_nested_fixed_model_nugget(dev,
                                                               directions,
                                                               range_precision,
                                                               model_type,
                                                               shared_nugget,
                                                               is_print,
                                                               nested_structure_count);
}

GEOSTATS_INLINE
vector<variogram> fit_directional_variogram_nested_auto_weighted(const std::vector<exp_variog> &dev,
                                                                 const std::vector<double> &directions,
                                                                 const double &degree_tolerance,
                                                                 const double &range_precision,
                                                                 const double &nugget_precision,
                                                                 const std::vector<double> &weight,
                                                                 bool is_print,
                                                                 const uint nested_structure_count)
{
    (void)degree_tolerance;
    (void)nugget_precision;

    if (dev.size() != directions.size())
        throw std::runtime_error("Directional fitting error: dev and directions size mismatch");
    if (weight.size() != dev.size())
        throw std::runtime_error("Directional fitting error: weight and dev size mismatch");
    if (nested_structure_count < 1 || nested_structure_count > kMaxNestedStructures)
        throw std::runtime_error("Directional fitting error: nested structure count must be in [1, " + std::to_string(kMaxNestedStructures) + "]");

    vector<variogram> first_pass(dev.size());
    vector<bool> enabled(dev.size(), false);

    for (size_t i = 0; i < dev.size(); ++i)
    {
        if (is_direction_disabled(dev.at(i)))
            continue;

        first_pass.at(i) = fit_variogram_nested_auto(dev.at(i),
                                                     range_precision,
                                                     nugget_precision,
                                                     is_print,
                                                     nested_structure_count);
        enabled.at(i) = true;
    }

    const double shared_nugget = weighted_average_nugget(first_pass, enabled, weight);
    const variogram_type dominant_model_type = most_frequent_directional_model_type(first_pass, enabled);

    return fit_directional_variogram_nested_fixed_model_nugget(dev,
                                                               directions,
                                                               range_precision,
                                                               dominant_model_type,
                                                               shared_nugget,
                                                               is_print,
                                                               nested_structure_count);
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////



GEOSTATS_INLINE
vector<variogram> fit_directional_variogram(const dir_exp_variog &dev,const double & degree_step, const double & degree_tolerance, const double &range_precision)
{
    vector<variogram> res_k (dev.N.size());

    // per ogni variogramma sperimentale direzionale bisogna fittare una funzione

    uint n_directions = dev.N.size();

    uint is_n_direction=0;    // parametro da modificare nel caso si voglia usare n_directions (=1) oppure degree_step e degree_tolerance (=0)
    vector<double> seq;

    if(is_n_direction==1)
    {
        seq.resize(n_directions+1);
        seq[0]=0;
        seq[n_directions]=180;
         for (uint i=1;i<seq.size()-1;i++)
         {
             seq[i] = seq[i-1] + 180 / n_directions ;
         }
    }

    else
    {
        n_directions = 180/degree_step;
        seq.resize(n_directions+1);

        seq[0]=0;
        for(uint i=1; i<seq.size();i++)
        {
            seq[i]= seq[i-1]+degree_step;
        }
    }

    for(uint k = 0; k< n_directions; k++)
    {
        if(dev.N.at(k).at(0)== 9999)
        {
            cout<<"NO FITTING is available for direction..."<<k<<endl;

            res_k.at(k).sill = 9999;
            res_k.at(k).range = 9999;
            res_k.at(k).nugget = 9999;
            res_k.at(k).type = "none";
            //cout<<"Variogram of direction "<<k<<": SILL..."<<res_k.at(k).sill<< " RANGE..."<<res_k.at(k).range<<" NUGGET..."<<res_k.at(k).nugget<<" MODEL..."<<res_k.at(k).type<<endl;
        }

        else
        {
            exp_variog ev_k;
            ev_k.N = dev.N.at(k);
            ev_k.h = dev.h.at(k);
            ev_k.gamma = dev.gamma.at(k);

            cout<<endl;
            if(is_n_direction==1)
                cout<<"########### Direction: "<<seq[k]<<" - "<<seq[k+1]<<" ##########"<<endl;
            else
                cout<<"###### Direction: "<<seq[k]<<" +/- "<<degree_tolerance<<" ######"<<endl;

            for(uint l=0; l<ev_k.N.size();l++)
                cout<<" N : "<<ev_k.N.at(l)<<"  h : "<<ev_k.h.at(l)<<"  gam :  "<<ev_k.gamma.at(l)<<endl;
            res_k.at(k) = fit_variogram3(ev_k, range_precision);
            cout<<"Variogram of direction "<<k<<": SILL..."<<res_k.at(k).sill<< "RANGE..."<<res_k.at(k).range<<"NUGGET..."<<res_k.at(k).nugget<<"MODEL..."<<res_k.at(k).type<<endl;
            cout<<"####################################"<<endl;
            cout<<endl;
        }
    }

    //ora che sono stati stimati i singoli valori di range sill e nugget, la funzione ritorna questi
    //valori pronti per essere elaborati da un'altra funzione che si occuperà di disegnare l'ellisse

    return res_k;
}

// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////


// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
GEOSTATS_INLINE
variogram fit_covariance_model(const exp_covar &ec, const double &variance_data)
{
    variogram res;

    vector<string> types={"Sph","Gau","Exp"};

    double nugget = ec.cov.at(0);
    double sill = variance_data - nugget;     //oppure c=1 e quindi sill=1-nugget (da rivedere)
    double c=sill;
    double c0=nugget;

    double range;

    double max_range=ec.h.at(ec.h.size()-1);
    double min_range=ec.h.at(1);
    double best_mse = DBL_MAX;
    double best_r = 0;
    uint best_str =0;

    vector<double> out(ec.cov.size()-1);
    for(unsigned int i=0; i<out.size(); i++)
        out.at(i)=1;


    // CRITERIO DI SELEZIONE MIGLIOR FITTING : MSE

    vector<double> mse(types.size());

    // Inizializzo a 0 i mean square error per ciascuno type model (sferico, gaussiano. esponenziale)
    for(uint i=0 ; i < mse.size() ; i++)
        mse.at(i)=0;

    for(unsigned int j=0; j<types.size();j++)
    {
        //SFERICO
        if(types.at(j) == "Sph")
        {
            //cout<<"SFERICO"<<endl;
            for(double r = min_range; r<max_range; r = r + max_range/100.0)
            {
                //cout<<"############"<<endl;
                //cout<<"r = "<<r<<endl;
                //cout<<"############"<<endl;
               for(unsigned int i=1; i<ec.cov.size(); i++)
               {
                   if(ec.h.at(i)<=r && ec.h.at(i)>0)
                       out.at(i-1) = variance_data  - ( c * ( (3 * ec.h.at(i)) / (2 * r) - 0.5 * pow(ec.h.at(i) / r , 3) ) + c0 );     //out[h <= range] <- c * ((3 * h[h <= range]) / (2 * range) - 1 / 2 * (h[h <= range] / range)^3)
                   else
                       out.at(i-1) =  c + c0;
               }
               double last_mse_j = mse.at(j);
               mse.at(j) = 0;
               int count = 0;

               int countGT1 = 0;

               for(unsigned int i=0; i<out.size(); i++)
               {
                   if(ec.cov.at(i+1)<=variance_data && countGT1<3)
                   {
                       count++;
                       mse.at(j) += pow((out.at(i) - ec.cov.at(i+1)),2) * (ec.N.at(i+1) / pow((ec.h.at(i+1)),1));
                       //cout<<" j "<<j<< " mse: "<<mse[j]<<" out: "<<out[i]<<" gamma: "<<ec.cov[i+1]<<" n: "<<ec.N[i+1]<<" h: "<<ec.h[i+1]<<endl;
                   }
                   else
                       countGT1++;
               }

               //mse.at(j)=mse.at(j)/count;

               mse.at(j)=mse.at(j);

               if(best_mse > mse[j])
               {
                   best_mse=mse[j];
                   //cout<<"SFERICO...BEST MSE for "<<j<<"..."<<best_mse<<"...con range = "<<r<<endl;
                   best_r = r;
                   best_str = j;
               }
               else
                   mse[j] = last_mse_j;
            }
            // Visualizzare out
            //cout<<"outSph"<<i<<": "<<out[i]<<endl;
        }

        //GAUSSIANO
        if(types.at(j) == "Gau")
        {
            //cout<<"GAUSSIAN"<<endl;
            for(double r = min_range; r<max_range; r = r + max_range/100.0)
            {
                //cout<<"############"<<endl;
                //cout<<"r = "<<r<<endl;
                //cout<<"############"<<endl;
               for(unsigned int i=1; i<ec.cov.size(); i++)
               {
                   if(ec.h.at(i)<=r && ec.h.at(i)>0)
                       out.at(i-1) = variance_data  - ( c * ( 1 - exp(-1*(pow(ec.h.at(i),2)/pow(r,2)))) + c0 );
                   else
                       out.at(i-1) =  c +c0 ;
               }
               double last_mse_j = mse.at(j);
               mse.at(j) = 0;
               int count = 0;

               int countGT1 = 0;

               for(unsigned int i=0; i<out.size(); i++)
               {
                   if(ec.cov.at(i+1)<=variance_data && countGT1<3)
                   {
                       count++;
                       mse.at(j) += pow((out.at(i) - ec.cov.at(i+1)),2) * (ec.N.at(i+1) / pow((ec.h.at(i+1)),1));
                       //cout<<" j "<<j<< " mse: "<<mse[j]<<" out: "<<out[i]<<" gamma: "<<ec.cov[i+1]<<" n: "<<ec.N[i+1]<<" h: "<<ec.h[i+1]<<endl;
                   }
                   else
                       countGT1++;
               }

               mse.at(j)=mse.at(j);

               //cout<<"prima dell'if..."<<best_mse<<"..."<<mse.at(j)<<"..."<<count<<endl;
               if(best_mse > mse.at(j))
               {
                   best_mse=mse.at(j);
                   //cout<<"GAUSSIANO...BEST MSE for "<<j<<"..."<<best_mse<<"...con range = "<<r<<endl;
                   best_r = r;
                   best_str = j;
               }
               else
                   mse.at(j) = last_mse_j;
            }
            // Visualizzare out
            //cout<<"outSph"<<i<<": "<<out[i]<<endl;
        }

        //EXPONENZIALE
        if(types.at(j) == "Exp")
        {
            //cout<<"EXPONENTIAL"<<endl;
            for(double r = min_range; r<max_range; r = r + max_range/100.0)
            {
                //cout<<"############"<<endl;
                //cout<<"r = "<<r<<endl;
                //cout<<"############"<<endl;
                for(unsigned int i=1; i<ec.cov.size(); i++)
               {
                   if(ec.h.at(i)<=r && ec.h.at(i)>0)
                       out.at(i-1) = variance_data  - ( c * ( 1 - exp(-(ec.h.at(i)/r))) + c0);
                   else
                       out.at(i-1) =  c+c0;
               }
               double last_mse_j = mse.at(j);
               mse.at(j) = 0;
               int count = 0;

               int countGT1 = 0;

               for(unsigned int i=0; i<out.size(); i++)
               {
                   if(ec.cov.at(i+1)<=variance_data && countGT1<3)
                   {
                       count++;
                       mse.at(j) += pow((out.at(i) - ec.cov.at(i+1)),2) * (ec.N.at(i+1) / pow((ec.h.at(i+1)),1));
                       //cout<<" j "<<j<< " mse: "<<mse[j]<<" out: "<<out[i]<<" gamma: "<<ec.cov[i+1]<<" n: "<<ec.N[i+1]<<" h: "<<ec.h[i+1]<<endl;
                   }
                   else
                       countGT1++;
               }

               //cout<<"prima dell'if..."<<best_mse<<"..."<<mse.at(j)<<"..."<<count<<endl;
               if(best_mse > mse[j])
               {
                   best_mse=mse[j];
                   //cout<<"ESPONENZIALE...BEST MSE for "<<j<<"..."<<best_mse<<"... con range = "<<r<<endl;
                   best_r = r;
                   best_str = j;
               }
               else
                   mse[j] = last_mse_j;
            }
            // Visualizzare out
            //cout<<"outSph"<<i<<": "<<out[i]<<endl;
        }
    }

    res.sill = sill;
    res.type = types.at(best_str);
    res.range = best_r;
    res.nugget = nugget;

    cout<<endl;
    cout<<"#####################################"<<endl;
    cout<<"###### FITTED COVARIANCE MODEL ######"<<endl;
    cout<<"#####################################"<<endl;
    cout<<"Model Type: "<<res.type<<endl;
    cout<<"Sill: "<<res.sill<<endl;
    cout<<"Nugget: "<<res.nugget<<endl;
    cout<<"Range: "<<res.range<<endl;
    cout<<"####################################"<<endl;
    cout<<"####################################"<<endl;
    cout<<endl;

    return res;
}
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////





// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
GEOSTATS_INLINE
double fit_covariance_at_h(const exp_covar &ec , double h)
{
    double cov_at_h;
    for(uint i=0; i< (ec.N.size()-1); i++)
    {
        if(ec.h.at(i)<h & ec.h.at(i+1)>h)
        {
            cov_at_h= ec.cov.at(i) + ( ( ( ec.cov.at(i+1) - ec.cov.at(i) ) / (ec.h.at(i+1) - ec.h.at(i) ) ) * (h - ec.h.at(i) ) );
            //cout<<"cov_at_h= "<<cov_at_h<<"   at h "<<h<<endl;
            //cout<<"ec.cov.at(i) = "<<ec.cov.at(i)<<endl;
            //cout<<"ec.cov.at(i+1) = "<<ec.cov.at(i+1)<<endl;
            //cout<<"ec.h.at(i) = "<<ec.h.at(i)<<endl;
            //cout<<"ec.h.at(i+1) = "<<ec.h.at(i+1)<<endl;
        }
    }
    return cov_at_h;
}

GEOSTATS_INLINE
double give_gamma_from_lag(const variogram & v, const double & h)
{
    if (v.has_nested_structures())
    {
        double gamma_value = v.nugget;
        for (size_t i = 0; i < v.structures.size(); ++i)
        {
            const variogram_structure &component = v.structures.at(i);
            gamma_value += component.sill * structure_response(component.type,
                                                               h,
                                                               isotropic_structure_range(component));
        }

        return gamma_value;
    }

    //SFERICO
    if(v.type == "Sph")
    {
        if(h<=v.range)
            return (v.sill * ( (3 * h) / (2 * v.range) - 0.5 * pow(h / v.range , 3) ) + v.nugget);
        else
            return (v.sill+v.nugget);
    }

    //GAUSSIANO
    if(v.type == "Gau")
        return (v.sill * ( 1 - exp(-1*(pow(h,2)/pow(v.range,2)))) + v.nugget);

    //EXPONENZIALE
    if(v.type == "Exp")
        return (v.sill * ( 1 - exp(-(h/v.range))) + v.nugget);

    return v.nugget;
}


GEOSTATS_INLINE
double give_cov_from_lag(const variogram & v, const double & h)
{
    double result;
    double value_variog = give_gamma_from_lag(v,h);

    result = v.total_sill() - value_variog;

    return result;

}


// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
// /////////////////////////////////////////////////////////////////////////////////////////////////
