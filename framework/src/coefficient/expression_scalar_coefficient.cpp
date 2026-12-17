#include "nexus/coefficient/expression_scalar_coefficient.hpp"

#include "mfem.hpp"

#include <cctype>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>
#include <map>
#include <tuple>

namespace Nexus {
namespace {

constexpr int expression_stack_capacity = 64;

enum class OpCode : int {
    Constant,
    Variable,
    X,
    Y,
    Z,
    Time,
    Negate,
    LogicalNot,
    Add,
    Subtract,
    Multiply,
    Divide,
    Modulo,
    Power,
    Less,
    LessEqual,
    Greater,
    GreaterEqual,
    Equal,
    NotEqual,
    LogicalAnd,
    LogicalOr,
    Sin,
    Cos,
    Tan,
    Asin,
    Acos,
    Atan,
    Sinh,
    Cosh,
    Tanh,
    Exp,
    Log,
    Log10,
    Sqrt,
    Abs,
    Floor,
    Ceil,
    Erf,
    Erfc,
    Atan2,
    Min,
    Max,
    Select,
    Clamp
};

struct Instruction {
    OpCode operation;
    int argument;
};

struct Program {
    std::vector<Instruction> instructions;
    std::vector<double> constants;
};

enum class TokenKind {
    End,
    Number,
    Identifier,
    Plus,
    Minus,
    Star,
    Slash,
    Percent,
    Power,
    LeftParen,
    RightParen,
    Comma,
    Question,
    Colon,
    Less,
    LessEqual,
    Greater,
    GreaterEqual,
    Equal,
    NotEqual,
    LogicalAnd,
    LogicalOr,
    LogicalNot
};

struct Token {
    TokenKind kind = TokenKind::End;
    double number = 0.0;
    std::string text;
    std::size_t position = 0;
};

bool identifierStart(char value)
{
    return std::isalpha(static_cast<unsigned char>(value)) || value == '_';
}

bool identifierPart(char value)
{
    return std::isalnum(static_cast<unsigned char>(value)) || value == '_';
}

class Lexer {
public:
    explicit Lexer(const std::string& expression) : expression_(expression) {}

    Token next()
    {
        while (position_ < expression_.size() &&
               std::isspace(static_cast<unsigned char>(expression_[position_]))) {
            ++position_;
        }
        Token token;
        token.position = position_;
        if (position_ == expression_.size()) { return token; }

        const char current = expression_[position_];
        if (std::isdigit(static_cast<unsigned char>(current)) || current == '.') {
            char* end = nullptr;
            token.number = std::strtod(expression_.c_str() + position_, &end);
            if (end == expression_.c_str() + position_) {
                fail("invalid numeric literal", position_);
            }
            position_ = static_cast<std::size_t>(end - expression_.c_str());
            token.kind = TokenKind::Number;
            return token;
        }
        if (identifierStart(current)) {
            const std::size_t start = position_++;
            while (position_ < expression_.size() && identifierPart(expression_[position_])) {
                ++position_;
            }
            token.kind = TokenKind::Identifier;
            token.text = expression_.substr(start, position_ - start);
            return token;
        }

        ++position_;
        switch (current) {
        case '+': token.kind = TokenKind::Plus; break;
        case '-': token.kind = TokenKind::Minus; break;
        case '*':
            if (match('*')) { token.kind = TokenKind::Power; }
            else { token.kind = TokenKind::Star; }
            break;
        case '/': token.kind = TokenKind::Slash; break;
        case '%': token.kind = TokenKind::Percent; break;
        case '^': token.kind = TokenKind::Power; break;
        case '(': token.kind = TokenKind::LeftParen; break;
        case ')': token.kind = TokenKind::RightParen; break;
        case ',': token.kind = TokenKind::Comma; break;
        case '?': token.kind = TokenKind::Question; break;
        case ':': token.kind = TokenKind::Colon; break;
        case '<': token.kind = match('=') ? TokenKind::LessEqual : TokenKind::Less; break;
        case '>': token.kind = match('=') ? TokenKind::GreaterEqual : TokenKind::Greater; break;
        case '=':
            if (!match('=')) { fail("use '==' for comparison", token.position); }
            token.kind = TokenKind::Equal;
            break;
        case '!': token.kind = match('=') ? TokenKind::NotEqual : TokenKind::LogicalNot; break;
        case '&':
            if (!match('&')) { fail("use '&&' for logical and", token.position); }
            token.kind = TokenKind::LogicalAnd;
            break;
        case '|':
            if (!match('|')) { fail("use '||' for logical or", token.position); }
            token.kind = TokenKind::LogicalOr;
            break;
        default: fail(std::string("unexpected character '") + current + "'", token.position);
        }
        return token;
    }

private:
    bool match(char expected)
    {
        if (position_ == expression_.size() || expression_[position_] != expected) {
            return false;
        }
        ++position_;
        return true;
    }

    [[noreturn]] static void fail(const std::string& message, std::size_t position)
    {
        throw std::runtime_error(
            "Expression parse error at column " + std::to_string(position + 1) + ": " + message);
    }

    const std::string& expression_;
    std::size_t position_ = 0;
};

bool isFunctionName(std::string_view name)
{
    return name == "sin" || name == "cos" || name == "tan" ||
           name == "asin" || name == "acos" || name == "atan" ||
           name == "sinh" || name == "cosh" || name == "tanh" ||
           name == "exp" || name == "log" || name == "log10" ||
           name == "sqrt" || name == "abs" || name == "floor" ||
           name == "ceil" || name == "erf" || name == "erfc" ||
           name == "pow" || name == "atan2" || name == "min" ||
           name == "max" || name == "if" || name == "clamp";
}

class Compiler {
public:
    Compiler(const std::string& expression,
             const std::map<std::string, double>& parameters, int dimension,
             const std::map<std::string, int>& variables = {})
        : expression_(expression), parameters_(parameters), dimension_(dimension),
          variables_(variables), lexer_(expression)
    {
        if (expression.empty()) { fail("expression must not be empty", 0); }
        if (dimension < 1 || dimension > 3) {
            throw std::runtime_error("Expression coefficient requires a 1D, 2D, or 3D mesh");
        }
        for (const auto& [name, value] : parameters_) {
            if (name.empty() || !identifierStart(name.front())) {
                throw std::runtime_error("Invalid expression parameter name: " + name);
            }
            for (char character : name) {
                if (!identifierPart(character)) {
                    throw std::runtime_error("Invalid expression parameter name: " + name);
                }
            }
            if (name == "t" || name == "x" || name == "y" || name == "z" ||
                name == "pi" || name == "e" || isFunctionName(name)) {
                throw std::runtime_error("Expression parameter uses reserved name: " + name);
            }
            if (!std::isfinite(value)) {
                throw std::runtime_error("Expression parameter must be finite: " + name);
            }
        }
        advance();
    }

    Program compile()
    {
        parseConditional();
        if (current_.kind != TokenKind::End) {
            fail("unexpected token", current_.position);
        }
        if (stack_depth_ != 1) {
            throw std::runtime_error("Internal expression compiler stack imbalance");
        }
        return std::move(program_);
    }

private:
    void parseConditional()
    {
        parseLogicalOr();
        if (accept(TokenKind::Question)) {
            parseConditional();
            expect(TokenKind::Colon, "expected ':' in conditional expression");
            parseConditional();
            emit(OpCode::Select, -2);
        }
    }

    void parseLogicalOr()
    {
        parseLogicalAnd();
        while (accept(TokenKind::LogicalOr)) {
            parseLogicalAnd();
            emit(OpCode::LogicalOr, -1);
        }
    }

    void parseLogicalAnd()
    {
        parseEquality();
        while (accept(TokenKind::LogicalAnd)) {
            parseEquality();
            emit(OpCode::LogicalAnd, -1);
        }
    }

    void parseEquality()
    {
        parseComparison();
        while (current_.kind == TokenKind::Equal || current_.kind == TokenKind::NotEqual) {
            const TokenKind operation = current_.kind;
            advance();
            parseComparison();
            emit(operation == TokenKind::Equal ? OpCode::Equal : OpCode::NotEqual, -1);
        }
    }

    void parseComparison()
    {
        parseAdditive();
        while (current_.kind == TokenKind::Less || current_.kind == TokenKind::LessEqual ||
               current_.kind == TokenKind::Greater || current_.kind == TokenKind::GreaterEqual) {
            const TokenKind operation = current_.kind;
            advance();
            parseAdditive();
            const OpCode code = operation == TokenKind::Less ? OpCode::Less
                : operation == TokenKind::LessEqual ? OpCode::LessEqual
                : operation == TokenKind::Greater ? OpCode::Greater : OpCode::GreaterEqual;
            emit(code, -1);
        }
    }

    void parseAdditive()
    {
        parseMultiplicative();
        while (current_.kind == TokenKind::Plus || current_.kind == TokenKind::Minus) {
            const TokenKind operation = current_.kind;
            advance();
            parseMultiplicative();
            emit(operation == TokenKind::Plus ? OpCode::Add : OpCode::Subtract, -1);
        }
    }

    void parseMultiplicative()
    {
        parseUnary();
        while (current_.kind == TokenKind::Star || current_.kind == TokenKind::Slash ||
               current_.kind == TokenKind::Percent) {
            const TokenKind operation = current_.kind;
            advance();
            parseUnary();
            emit(operation == TokenKind::Star ? OpCode::Multiply
                 : operation == TokenKind::Slash ? OpCode::Divide : OpCode::Modulo, -1);
        }
    }

    void parseUnary()
    {
        if (accept(TokenKind::Plus)) { parseUnary(); return; }
        if (accept(TokenKind::Minus)) { parseUnary(); emit(OpCode::Negate, 0); return; }
        if (accept(TokenKind::LogicalNot)) {
            parseUnary();
            emit(OpCode::LogicalNot, 0);
            return;
        }
        parsePower();
    }

    void parsePower()
    {
        parsePrimary();
        if (accept(TokenKind::Power)) {
            parseUnary();
            emit(OpCode::Power, -1);
        }
    }

    void parsePrimary()
    {
        if (current_.kind == TokenKind::Number) {
            pushConstant(current_.number);
            advance();
            return;
        }
        if (accept(TokenKind::LeftParen)) {
            parseConditional();
            expect(TokenKind::RightParen, "expected ')'");
            return;
        }
        if (current_.kind != TokenKind::Identifier) {
            fail("expected a number, symbol, function, or '('", current_.position);
        }

        const std::string name = current_.text;
        const std::size_t position = current_.position;
        advance();
        if (accept(TokenKind::LeftParen)) {
            parseFunction(name, position);
            return;
        }
        pushSymbol(name, position);
    }

    void parseFunction(const std::string& name, std::size_t position)
    {
        int arguments = 0;
        if (current_.kind != TokenKind::RightParen) {
            do {
                parseConditional();
                ++arguments;
            } while (accept(TokenKind::Comma));
        }
        expect(TokenKind::RightParen, "expected ')' after function arguments");

        OpCode operation;
        int expected_arguments = 1;
        if (name == "sin") operation = OpCode::Sin;
        else if (name == "cos") operation = OpCode::Cos;
        else if (name == "tan") operation = OpCode::Tan;
        else if (name == "asin") operation = OpCode::Asin;
        else if (name == "acos") operation = OpCode::Acos;
        else if (name == "atan") operation = OpCode::Atan;
        else if (name == "sinh") operation = OpCode::Sinh;
        else if (name == "cosh") operation = OpCode::Cosh;
        else if (name == "tanh") operation = OpCode::Tanh;
        else if (name == "exp") operation = OpCode::Exp;
        else if (name == "log") operation = OpCode::Log;
        else if (name == "log10") operation = OpCode::Log10;
        else if (name == "sqrt") operation = OpCode::Sqrt;
        else if (name == "abs") operation = OpCode::Abs;
        else if (name == "floor") operation = OpCode::Floor;
        else if (name == "ceil") operation = OpCode::Ceil;
        else if (name == "erf") operation = OpCode::Erf;
        else if (name == "erfc") operation = OpCode::Erfc;
        else if (name == "pow") { operation = OpCode::Power; expected_arguments = 2; }
        else if (name == "atan2") { operation = OpCode::Atan2; expected_arguments = 2; }
        else if (name == "min") { operation = OpCode::Min; expected_arguments = 2; }
        else if (name == "max") { operation = OpCode::Max; expected_arguments = 2; }
        else if (name == "if") { operation = OpCode::Select; expected_arguments = 3; }
        else if (name == "clamp") { operation = OpCode::Clamp; expected_arguments = 3; }
        else { fail("unknown function '" + name + "'", position); }

        if (arguments != expected_arguments) {
            fail("function '" + name + "' expects " +
                 std::to_string(expected_arguments) + " argument(s)", position);
        }
        emit(operation, 1 - expected_arguments);
    }

    void pushSymbol(const std::string& name, std::size_t position)
    {
        if (name == "x") { emit(OpCode::X, 1); return; }
        if (name == "y") {
            if (dimension_ < 2) { fail("symbol 'y' is unavailable on a 1D mesh", position); }
            emit(OpCode::Y, 1);
            return;
        }
        if (name == "z") {
            if (dimension_ < 3) {
                fail("symbol 'z' is available only on a 3D mesh", position);
            }
            emit(OpCode::Z, 1);
            return;
        }
        if (name == "t") { emit(OpCode::Time, 1); return; }
        if (name == "pi") { pushConstant(3.141592653589793238462643383279502884); return; }
        if (name == "e") { pushConstant(2.718281828459045235360287471352662498); return; }
        const auto parameter = parameters_.find(name);
        if (parameter != parameters_.end()) { pushConstant(parameter->second); return; }
        const auto variable = variables_.find(name);
        if (variable != variables_.end()) { emit(OpCode::Variable, 1, variable->second); return; }
        fail("unknown symbol '" + name + "'", position);
    }

    void pushConstant(double value)
    {
        if (!std::isfinite(value)) {
            fail("numeric constants must be finite", current_.position);
        }
        const int index = static_cast<int>(program_.constants.size());
        program_.constants.push_back(value);
        emit(OpCode::Constant, 1, index);
    }

    void emit(OpCode operation, int stack_change, int argument = 0)
    {
        stack_depth_ += stack_change;
        if (stack_depth_ < 1) {
            throw std::runtime_error("Internal expression compiler stack underflow");
        }
        max_stack_depth_ = max_stack_depth_ > stack_depth_ ? max_stack_depth_ : stack_depth_;
        if (max_stack_depth_ > expression_stack_capacity) {
            throw std::runtime_error(
                "Expression requires more than " +
                std::to_string(expression_stack_capacity) + " temporary values");
        }
        program_.instructions.push_back({operation, argument});
    }

    bool accept(TokenKind kind)
    {
        if (current_.kind != kind) { return false; }
        advance();
        return true;
    }

    void expect(TokenKind kind, const char* message)
    {
        if (!accept(kind)) { fail(message, current_.position); }
    }

    void advance() { current_ = lexer_.next(); }

    [[noreturn]] void fail(const std::string& message, std::size_t position) const
    {
        throw std::runtime_error(
            "Expression '" + expression_ + "' at column " +
            std::to_string(position + 1) + ": " + message);
    }

    const std::string& expression_;
    const std::map<std::string, double>& parameters_;
    int dimension_;
    const std::map<std::string, int>& variables_;
    Lexer lexer_;
    Token current_;
    Program program_;
    int stack_depth_ = 0;
    int max_stack_depth_ = 0;
};

MFEM_HOST_DEVICE double executeExpression(
    const Instruction* instructions, int instruction_count,
    const double* constants, const double* variables,
    double x, double y, double z, double time)
{
    double stack[expression_stack_capacity];
    int top = 0;
    for (int index = 0; index < instruction_count; ++index) {
        const Instruction instruction = instructions[index];
        switch (instruction.operation) {
        case OpCode::Constant: stack[top++] = constants[instruction.argument]; break;
        case OpCode::Variable: stack[top++] = variables[instruction.argument]; break;
        case OpCode::X: stack[top++] = x; break;
        case OpCode::Y: stack[top++] = y; break;
        case OpCode::Z: stack[top++] = z; break;
        case OpCode::Time: stack[top++] = time; break;
        case OpCode::Negate: stack[top - 1] = -stack[top - 1]; break;
        case OpCode::LogicalNot: stack[top - 1] = stack[top - 1] == 0.0 ? 1.0 : 0.0; break;
        case OpCode::Add: stack[top - 2] += stack[top - 1]; --top; break;
        case OpCode::Subtract: stack[top - 2] -= stack[top - 1]; --top; break;
        case OpCode::Multiply: stack[top - 2] *= stack[top - 1]; --top; break;
        case OpCode::Divide: stack[top - 2] /= stack[top - 1]; --top; break;
        case OpCode::Modulo: stack[top - 2] = fmod(stack[top - 2], stack[top - 1]); --top; break;
        case OpCode::Power: stack[top - 2] = pow(stack[top - 2], stack[top - 1]); --top; break;
        case OpCode::Less: stack[top - 2] = stack[top - 2] < stack[top - 1]; --top; break;
        case OpCode::LessEqual: stack[top - 2] = stack[top - 2] <= stack[top - 1]; --top; break;
        case OpCode::Greater: stack[top - 2] = stack[top - 2] > stack[top - 1]; --top; break;
        case OpCode::GreaterEqual: stack[top - 2] = stack[top - 2] >= stack[top - 1]; --top; break;
        case OpCode::Equal: stack[top - 2] = stack[top - 2] == stack[top - 1]; --top; break;
        case OpCode::NotEqual: stack[top - 2] = stack[top - 2] != stack[top - 1]; --top; break;
        case OpCode::LogicalAnd:
            stack[top - 2] = stack[top - 2] != 0.0 && stack[top - 1] != 0.0; --top; break;
        case OpCode::LogicalOr:
            stack[top - 2] = stack[top - 2] != 0.0 || stack[top - 1] != 0.0; --top; break;
        case OpCode::Sin: stack[top - 1] = sin(stack[top - 1]); break;
        case OpCode::Cos: stack[top - 1] = cos(stack[top - 1]); break;
        case OpCode::Tan: stack[top - 1] = tan(stack[top - 1]); break;
        case OpCode::Asin: stack[top - 1] = asin(stack[top - 1]); break;
        case OpCode::Acos: stack[top - 1] = acos(stack[top - 1]); break;
        case OpCode::Atan: stack[top - 1] = atan(stack[top - 1]); break;
        case OpCode::Sinh: stack[top - 1] = sinh(stack[top - 1]); break;
        case OpCode::Cosh: stack[top - 1] = cosh(stack[top - 1]); break;
        case OpCode::Tanh: stack[top - 1] = tanh(stack[top - 1]); break;
        case OpCode::Exp: stack[top - 1] = exp(stack[top - 1]); break;
        case OpCode::Log: stack[top - 1] = log(stack[top - 1]); break;
        case OpCode::Log10: stack[top - 1] = log10(stack[top - 1]); break;
        case OpCode::Sqrt: stack[top - 1] = sqrt(stack[top - 1]); break;
        case OpCode::Abs: stack[top - 1] = fabs(stack[top - 1]); break;
        case OpCode::Floor: stack[top - 1] = floor(stack[top - 1]); break;
        case OpCode::Ceil: stack[top - 1] = ceil(stack[top - 1]); break;
        case OpCode::Erf: stack[top - 1] = erf(stack[top - 1]); break;
        case OpCode::Erfc: stack[top - 1] = erfc(stack[top - 1]); break;
        case OpCode::Atan2:
            stack[top - 2] = atan2(stack[top - 2], stack[top - 1]); --top; break;
        case OpCode::Min:
            stack[top - 2] = stack[top - 2] < stack[top - 1] ? stack[top - 2] : stack[top - 1];
            --top;
            break;
        case OpCode::Max:
            stack[top - 2] = stack[top - 2] > stack[top - 1] ? stack[top - 2] : stack[top - 1];
            --top;
            break;
        case OpCode::Select:
            stack[top - 3] = stack[top - 3] != 0.0 ? stack[top - 2] : stack[top - 1];
            top -= 2;
            break;
        case OpCode::Clamp:
            stack[top - 3] = stack[top - 3] < stack[top - 2] ? stack[top - 2]
                : stack[top - 3] > stack[top - 1] ? stack[top - 1] : stack[top - 3];
            top -= 2;
            break;
        }
    }
    return stack[0];
}

} // namespace

namespace detail {

class ExpressionCoefficientAdapter final : public mfem::Coefficient {
public:
    ExpressionCoefficientAdapter(const std::string& expression,
                                 const std::map<std::string, double>& parameters,
                                 int dimension,
                                 const std::map<std::string, int>& variables = {})
        : dimension_(dimension), variable_count_(static_cast<int>(variables.size()))
    {
        Program program = Compiler(expression, parameters, dimension, variables).compile();
        instructions_.SetSize(static_cast<int>(program.instructions.size()));
        for (int index = 0; index < instructions_.Size(); ++index) {
            instructions_[index] = program.instructions[static_cast<std::size_t>(index)];
        }
        constants_.SetSize(static_cast<int>(program.constants.size()));
        for (int index = 0; index < constants_.Size(); ++index) {
            constants_[index] = program.constants[static_cast<std::size_t>(index)];
        }
    }

    double Eval(mfem::ElementTransformation& transformation,
                const mfem::IntegrationPoint& point) override
    {
        mfem::Vector coordinates;
        transformation.Transform(point, coordinates);
        return executeExpression(
            instructions_.HostRead(), instructions_.Size(), constants_.HostRead(), nullptr,
            coordinates[0], dimension_ > 1 ? coordinates[1] : 0.0,
            dimension_ > 2 ? coordinates[2] : 0.0, GetTime());
    }

    void Project(mfem::QuadratureFunction& values) override
    {
        auto& space = *values.GetSpace();
        const bool face = dynamic_cast<mfem::FaceQuadratureSpace*>(&space) != nullptr;
        const int face_type = face
            ? static_cast<int>(static_cast<mfem::FaceQuadratureSpace&>(space).GetFaceType())
            : -1;
        const auto* rule = space.GetNE() == 0 ? nullptr : &space.GetIntRule(0);
        const CacheKey key{space.GetMesh(), rule, face, face_type, space.GetNE(),
                           space.GetMesh()->GetSequence(),space.GetMesh()->GetNodesSequence(),revision_, GetTime()};
        const auto cached = cache_.find(key);
        if (cached != cache_.end()) {
            static_cast<mfem::Vector&>(values) = *cached->second;
            return;
        }
        auto computed = std::make_unique<mfem::QuadratureFunction>(&space);
        if (auto* elements = dynamic_cast<mfem::QuadratureSpace*>(&space)) {
            projectElements(*elements, *computed);
        } else if (auto* faces = dynamic_cast<mfem::FaceQuadratureSpace*>(&space)) {
            projectFaces(*faces, *computed);
        } else {
            mfem::Coefficient::Project(values);
            return;
        }
        static_cast<mfem::Vector&>(values) = *computed;
        cache_.emplace(key, std::move(computed));
        ++projection_count_;
    }

    void SetTime(double time)override
    {
        if (time != GetTime()) { cache_.clear(); }
        mfem::Coefficient::SetTime(time);
    }
    void setTime(double time){SetTime(time);}
    void setRevision(std::uint64_t revision)
    {
        if (revision != revision_) { cache_.clear(); }
        revision_ = revision;
    }
    std::uint64_t projectionCount() const noexcept { return projection_count_; }

    double evaluate(const mfem::Vector& coordinates, double time,
                    const double* variables) const
    {
        return executeExpression(instructions_.HostRead(), instructions_.Size(),
                                 constants_.HostRead(), variables,
                                 coordinates.Size() > 0 ? coordinates[0] : 0.0,
                                 coordinates.Size() > 1 ? coordinates[1] : 0.0,
                                 coordinates.Size() > 2 ? coordinates[2] : 0.0, time);
    }

private:
    static void requireUniformRule(mfem::QuadratureSpaceBase& space)
    {
        const auto* rule = &space.GetIntRule(0);
        for (int entity = 1; entity < space.GetNE(); ++entity) {
            MFEM_VERIFY(&space.GetIntRule(entity) == rule,
                        "Expression projection requires one integration rule");
        }
    }

    void projectElements(mfem::QuadratureSpace& space, mfem::QuadratureFunction& values)
    {
        if (space.GetNE() == 0) { values = 0.0; return; }
        requireUniformRule(space);
        const auto& rule = space.GetIntRule(0);
        auto* geometry = space.GetMesh()->GetGeometricFactors(
            rule, mfem::GeometricFactors::COORDINATES);
        project(geometry->X, space.GetNE(), rule.GetNPoints(),
                space.GetMesh()->SpaceDimension(), values);
    }

    void projectFaces(mfem::FaceQuadratureSpace& space, mfem::QuadratureFunction& values)
    {
        if (space.GetNE() == 0) { values = 0.0; return; }
        requireUniformRule(space);
        const auto& rule = space.GetIntRule(0);
        auto* geometry = space.GetMesh()->GetFaceGeometricFactors(
            rule, mfem::FaceGeometricFactors::COORDINATES, space.GetFaceType());
        project(geometry->X, space.GetNE(), rule.GetNPoints(),
                space.GetMesh()->SpaceDimension(), values);
    }

public:
    void project(const mfem::Vector& coordinates, int entities, int points,
                 int dimension, mfem::QuadratureFunction& values,
                 const double* variable_data = nullptr,
                 int variable_stride = 0)
    {
        MFEM_VERIFY(dimension == dimension_, "Expression coefficient mesh dimension changed");
        values.SetVDim(1);
        MFEM_VERIFY(values.Size() == entities * points,
                    "Unexpected expression quadrature storage size");
        const auto physical_coordinates =
            mfem::Reshape(coordinates.Read(), points, dimension, entities);
        auto output = mfem::Reshape(values.Write(), points, entities);
        const Instruction* instruction_data = instructions_.Read();
        const double* constant_data = constants_.Read();
        const int instruction_count = instructions_.Size();
        const double time = GetTime();
        mfem::forall(entities * points, [=] MFEM_HOST_DEVICE(int index) {
            const int point = index % points;
            const int entity = index / points;
            const double x = physical_coordinates(point, 0, entity);
            const double y = dimension > 1 ? physical_coordinates(point, 1, entity) : 0.0;
            const double z = dimension > 2 ? physical_coordinates(point, 2, entity) : 0.0;
            const double* variables = variable_data
                ? variable_data + index * variable_stride : nullptr;
            output(point, entity) = executeExpression(
                instruction_data, instruction_count, constant_data, variables,
                x, y, z, time);
        });
    }

private:
    using CacheKey = std::tuple<const mfem::Mesh*, const mfem::IntegrationRule*, bool,
                                int, int, long, long, std::uint64_t, double>;
    int dimension_;
    mfem::Array<Instruction> instructions_;
    mfem::Vector constants_;
    std::map<CacheKey, std::unique_ptr<mfem::QuadratureFunction>> cache_;
    std::uint64_t revision_ = 0;
    std::uint64_t projection_count_ = 0;
    int variable_count_ = 0;
};

} // namespace detail

namespace detail {
class CoupledExpressionCoefficientAdapter final : public mfem::Coefficient {
public:
    CoupledExpressionCoefficientAdapter(const std::string& expression,
                                        const std::map<std::string, double>& parameters,
                                        int dimension,
                                        const std::map<std::string, int>& variables,
                                        std::vector<const mfem::GridFunction*> fields)
        : expression_(expression, parameters, dimension, variables),
          fields_(std::move(fields)) {}
    double Eval(mfem::ElementTransformation& transformation,
                const mfem::IntegrationPoint& point) override {
        mfem::Vector coordinates;
        transformation.Transform(point, coordinates);
        values_.SetSize(static_cast<int>(fields_.size()));
        for (int i = 0; i < values_.Size(); ++i) {
            values_[i] = fields_[static_cast<std::size_t>(i)]->GetValue(transformation, point);
        }
        const double result=expression_.evaluate(coordinates, GetTime(), values_.HostRead());
        if(!std::isfinite(result)) {
            std::string inputs;for(int i=0;i<values_.Size();++i)inputs+=" "+std::to_string(values_[i]);
            throw std::runtime_error("Nonfinite coupled-expression point at element "+std::to_string(transformation.ElementNo)+"; inputs:"+inputs);
        }
        return result;
    }
    void Project(mfem::QuadratureFunction& values) override
    {
        auto& space = *values.GetSpace();
        const bool face = dynamic_cast<mfem::FaceQuadratureSpace*>(&space) != nullptr;
        const int face_type = face
            ? static_cast<int>(static_cast<mfem::FaceQuadratureSpace&>(space).GetFaceType())
            : -1;
        const auto* rule = space.GetNE() == 0 ? nullptr : &space.GetIntRule(0);
        const CacheKey key{space.GetMesh(), rule, face, face_type, space.GetNE(),
                           space.GetMesh()->GetSequence(),space.GetMesh()->GetNodesSequence(),revision_, GetTime()};
        const auto cached = cache_.find(key);
        if (cached != cache_.end()) {
            static_cast<mfem::Vector&>(values) = *cached->second;
            return;
        }

        auto computed = std::make_unique<mfem::QuadratureFunction>(&space);
        if (auto* elements = dynamic_cast<mfem::QuadratureSpace*>(&space)) {
            projectElements(*elements, *computed);
        } else if (auto* faces = dynamic_cast<mfem::FaceQuadratureSpace*>(&space)) {
            projectFaces(*faces, *computed);
        } else {
            mfem::Coefficient::Project(values);
            return;
        }
        static_cast<mfem::Vector&>(values) = *computed;
        cache_.emplace(key, std::move(computed));
        ++projection_count_;
    }
    void SetTime(double time)override
    {
        if (time != GetTime()) { cache_.clear(); }
        expression_.setTime(time);
        mfem::Coefficient::SetTime(time);
    }
    void setTime(double time){SetTime(time);}
    void setRevision(std::uint64_t revision)
    {
        if (revision != revision_) { cache_.clear(); }
        revision_ = revision;
        expression_.setRevision(revision);
    }
    std::uint64_t projectionCount() const noexcept { return projection_count_; }
    std::unique_ptr<StateSnapshot> checkpointState(){const double time=GetTime();const auto revision=revision_;return stateSnapshot([this,time,revision]{setTime(time);setRevision(revision);cache_.clear();});}


private:
    static void requireUniformRule(mfem::QuadratureSpaceBase& space)
    {
        const auto* rule = &space.GetIntRule(0);
        for (int entity = 1; entity < space.GetNE(); ++entity) {
            MFEM_VERIFY(&space.GetIntRule(entity) == rule,
                        "Coupled expression projection requires one integration rule");
        }
    }

    void projectElements(mfem::QuadratureSpace& space,
                         mfem::QuadratureFunction& values)
    {
        if (space.GetNE() == 0) { values = 0.0; return; }
        requireUniformRule(space);
        const auto& rule = space.GetIntRule(0);
        auto* geometry = space.GetMesh()->GetGeometricFactors(
            rule, mfem::GeometricFactors::COORDINATES);
        project(space, geometry->X, space.GetNE(), rule.GetNPoints(),
                space.GetMesh()->SpaceDimension(), values);
    }

    void projectFaces(mfem::FaceQuadratureSpace& space,
                      mfem::QuadratureFunction& values)
    {
        if (space.GetNE() == 0) { values = 0.0; return; }
        requireUniformRule(space);
        const auto& rule = space.GetIntRule(0);
        auto* geometry = space.GetMesh()->GetFaceGeometricFactors(
            rule, mfem::FaceGeometricFactors::COORDINATES, space.GetFaceType());
        project(space, geometry->X, space.GetNE(), rule.GetNPoints(),
                space.GetMesh()->SpaceDimension(), values);
    }

public:
    void project(mfem::QuadratureSpaceBase& space, const mfem::Vector& coordinates,
                 int entities, int points, int dimension,
                 mfem::QuadratureFunction& values)
    {
        const int total_points = entities * points;
        const int variable_count = static_cast<int>(fields_.size());
        mfem::Vector dependency_data(total_points * variable_count);
        mfem::QuadratureFunction sampled_field(&space);
        double* dependencies = dependency_data.Write();
        for (int variable = 0; variable < variable_count; ++variable) {
            sampled_field.ProjectGridFunction(*fields_[static_cast<std::size_t>(variable)]);
            MFEM_VERIFY(sampled_field.GetVDim() == 1 &&
                        sampled_field.Size() == total_points,
                        "Coupled expression dependencies must be scalar fields");
            const double* samples = sampled_field.Read();
            mfem::forall(total_points, [=] MFEM_HOST_DEVICE(int index) {
                dependencies[index * variable_count + variable] = samples[index];
            });
        }
        expression_.project(coordinates, entities, points, dimension, values,
                            dependency_data.Read(), variable_count);
    }

private:
    using CacheKey = std::tuple<const mfem::Mesh*, const mfem::IntegrationRule*, bool,
                                int, int, long, long, std::uint64_t, double>;
    ExpressionCoefficientAdapter expression_;
    std::vector<const mfem::GridFunction*> fields_;
    mfem::Vector values_;
    std::map<CacheKey, std::unique_ptr<mfem::QuadratureFunction>> cache_;
    std::uint64_t revision_ = 0;
    std::uint64_t projection_count_ = 0;
};
} // namespace detail

CoupledExpressionScalarCoefficient::CoupledExpressionScalarCoefficient(
    std::string expression, std::map<std::string, double> parameters, int dimension,
    std::vector<std::string> variables,
    std::vector<const mfem::GridFunction*> fields)
{
    if (variables.size() != fields.size() || variables.empty()) {
        throw std::runtime_error("Coupled expression requires one field per variable");
    }
    std::map<std::string, int> variable_map;
    for (std::size_t i = 0; i < variables.size(); ++i) {
        if (!fields[i]) {
            throw std::runtime_error("Coupled expression field must not be null: " + variables[i]);
        }
        if (variables[i] == "x" || variables[i] == "y" || variables[i] == "z" ||
            variables[i] == "t" || variables[i] == "pi" || variables[i] == "e") {
            throw std::runtime_error("Coupled expression variable uses reserved name: " + variables[i]);
        }
        if (!variable_map.emplace(variables[i], static_cast<int>(i)).second) {
            throw std::runtime_error("Duplicate coupled expression variable: " + variables[i]);
        }
    }
    coefficient_ = std::make_unique<detail::CoupledExpressionCoefficientAdapter>(
        expression, parameters, dimension, variable_map, std::move(fields));
}

CoupledExpressionScalarCoefficient::~CoupledExpressionScalarCoefficient() = default;
std::unique_ptr<StateSnapshot> CoupledExpressionScalarCoefficient::checkpointState(){return coefficient_->checkpointState();}

mfem::Coefficient& CoupledExpressionScalarCoefficient::coefficient() { return *coefficient_; }

void CoupledExpressionScalarCoefficient::setTime(double time)
{
    coefficient_->setTime(time);
}

void CoupledExpressionScalarCoefficient::update(const CoefficientUpdateContext& context)
{
    setTime(context.time);
    coefficient_->setRevision(context.revision);
}

std::uint64_t CoupledExpressionScalarCoefficient::projectionCount() const noexcept
{
    return coefficient_->projectionCount();
}

ExpressionScalarCoefficient::ExpressionScalarCoefficient(
    std::string expression, std::map<std::string, double> parameters, int dimension)
    : expression_(std::move(expression)),
      coefficient_(std::make_unique<detail::ExpressionCoefficientAdapter>(
          expression_, parameters, dimension))
{
}

ExpressionScalarCoefficient::~ExpressionScalarCoefficient() = default;

mfem::Coefficient& ExpressionScalarCoefficient::coefficient() { return *coefficient_; }

void ExpressionScalarCoefficient::setTime(double time)
{
    coefficient_->setTime(time);
}

double ExpressionScalarCoefficient::evaluate(const mfem::Vector& coordinates,double time)const
{
    return coefficient_->evaluate(coordinates,time,nullptr);
}

void ExpressionScalarCoefficient::update(const CoefficientUpdateContext& context)
{
    coefficient_->setTime(context.time);
    coefficient_->setRevision(context.revision);
}

std::uint64_t ExpressionScalarCoefficient::projectionCount() const noexcept
{
    return coefficient_->projectionCount();
}

} // namespace Nexus

namespace Nexus {
struct RegionalTimeCoefficient::Impl {
    std::vector<Program> programs;
    struct Adapter final:mfem::PWConstCoefficient,RevisedCoefficient {
        std::vector<Program>& programs;std::uint64_t revision_=0;
        // PWConstCoefficient::Eval/operator() read its host table directly.
        // Project marks that table device-used, after which UpdateConstants
        // can leave its host copy stale. Keep the inherited table host-owned
        // and use a separate, persistent projection cache for device access.
        mfem::PWConstCoefficient projection_values;
        explicit Adapter(std::vector<Program>& data)
            :mfem::PWConstCoefficient(static_cast<int>(data.size())),programs(data),
             projection_values(static_cast<int>(data.size())){SetTime(0);}
        void SetTime(double time)override {
            mfem::Coefficient::SetTime(time);mfem::Vector values(programs.size());bool changed=revision_==0;
            for(int i=0;i<values.Size();++i){const auto& p=programs[i];values[i]=executeExpression(p.instructions.data(),p.instructions.size(),p.constants.data(),nullptr,0,0,0,time);if(!std::isfinite(values[i]))throw std::runtime_error("Regional time coefficient is non-finite");changed=changed||values[i]!=(*this)(i+1);}
            if(changed){UpdateConstants(values);projection_values.UpdateConstants(values);++revision_;}
        }
        void Project(mfem::QuadratureFunction& values)override{projection_values.Project(values);}
        std::uint64_t revision()const override{return revision_;}
    };
    std::unique_ptr<Adapter> adapter;
    explicit Impl(const std::string& expressions) {
        std::size_t begin=0;
        while(begin<=expressions.size()){auto end=expressions.find(';',begin);auto expression=expressions.substr(begin,end==std::string::npos?end:end-begin);auto program=Compiler(expression,{},3).compile();for(const auto& i:program.instructions)if(i.operation==OpCode::X||i.operation==OpCode::Y||i.operation==OpCode::Z)throw std::runtime_error("Regional time coefficient cannot read spatial coordinates");programs.push_back(std::move(program));if(end==std::string::npos)break;begin=end+1;}
        adapter=std::make_unique<Adapter>(programs);
    }
};
RegionalTimeCoefficient::RegionalTimeCoefficient(const std::string& expression):impl_(std::make_unique<Impl>(expression)){}
RegionalTimeCoefficient::~RegionalTimeCoefficient()=default;
mfem::Coefficient& RegionalTimeCoefficient::coefficient(){return *impl_->adapter;}
void RegionalTimeCoefficient::setTime(double time){impl_->adapter->SetTime(time);}
}
