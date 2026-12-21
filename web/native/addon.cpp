#include <napi.h>
#include <algorithm>
#include <cmath>
#include "solver.hpp"

namespace {
double number(const Napi::Value& value) {
    if (!value.IsNumber() || !std::isfinite(value.As<Napi::Number>().DoubleValue()))
        throw Napi::RangeError::New(value.Env(), "Проверьте числовые параметры");
    return value.As<Napi::Number>().DoubleValue();
}

int grid(const Napi::Value& value, std::initializer_list<int> allowed) {
    const double n = number(value);
    if (std::find(allowed.begin(), allowed.end(), n) == allowed.end())
        throw Napi::RangeError::New(value.Env(), "Проверьте сетку");
    return static_cast<int>(n);
}

Napi::Object result(Napi::Float64Array frames, power::Diagnostics stats) {
    auto out = Napi::Object::New(frames.Env());
    out.Set("frames", frames);
    out.Set("residual", stats.residual);
    out.Set("maxIterations", stats.max_iterations);
    out.Set("tolerance", power::tolerance);
    return out;
}

Napi::Value step(const Napi::CallbackInfo& args) {
    const int n = grid(args[0], {8, 10, 16, 20, 50, 64, 100, 200, 500, 1000});
    if (args.Length() == 2 && args[1].IsTypedArray()) {
        auto out = args[1].As<Napi::TypedArray>();
        if (out.TypedArrayType() == napi_float64_array &&
            out.ElementLength() == static_cast<size_t>(n*n)) {
            auto field = args[1].As<Napi::Float64Array>();
            return result(field, power::step(n, field.Data()));
        }
    }
    if (args.Length() != 1)
        throw Napi::RangeError::New(args.Env(), "Проверьте параметры ступеньки");
    auto field = Napi::Float64Array::New(args.Env(), n*n);
    return result(field, power::step(n, field.Data()));
}

Napi::Value transport(const Napi::CallbackInfo& args) {
    const int n = grid(args[0], {8, 16, 32, 64});
    const double dt = number(args[1]), t = number(args[2]);
    if (args.Length() != 3 || (dt != .0025 && dt != .005 && dt != .01) ||
        t < dt || t > 1 || std::abs(std::round(t/dt)*dt - t) > 1e-12)
        throw Napi::RangeError::New(args.Env(), "Проверьте шаг и конечное время");
    const int steps = static_cast<int>(std::round(t/dt));
    auto frames = Napi::Float64Array::New(args.Env(), n*n*steps);
    try {
        return result(frames, power::transport(n, dt, steps, frames.Data()));
    } catch (const std::exception& e) {
        throw Napi::Error::New(args.Env(), e.what());
    }
}

Napi::Object init(Napi::Env env, Napi::Object exports) {
    exports.Set("step", Napi::Function::New(env, step));
    exports.Set("transport", Napi::Function::New(env, transport));
    return exports;
}
}
NODE_API_MODULE(powerlaw, init)
