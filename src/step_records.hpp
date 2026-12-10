// Reading the records of a STEP (ISO 10303-21) file: shared by the readers
// of bodies, of free-form geometry and of assemblies. Internal to the library.

#pragma once

#include <cctype>
#include <cstdlib>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

#include "cad/nurbs.hpp"

namespace cad::brep::detail {

struct Value {
    enum Kind { Null, Ref, Number, String, Enum, List, Typed } kind = Null;
    double number = 0.0;
    int ref = 0;
    std::string text;  // string contents, enum name or type name
    std::vector<Value> items;
};

struct Record {
    std::string type;  // empty for a complex (multi-type) entity
    std::vector<Value> args;
    std::vector<Record> parts;  // of a complex entity: each type with its own parameters
};

[[noreturn]] inline void fail(const std::string& message) { throw std::runtime_error("STEP: " + message); }

class Parser {
public:
    explicit Parser(const std::string& text) : src_(text) {}

    std::map<int, Record> parse() {
        const std::size_t data = src_.find("DATA;");
        if (src_.find("ISO-10303-21") == std::string::npos || data == std::string::npos) {
            fail("not a STEP file (no ISO-10303-21 header or DATA section)");
        }
        pos_ = data + 5;
        std::map<int, Record> records;
        for (skip(); pos_ < src_.size(); skip()) {
            if (src_.compare(pos_, 6, "ENDSEC") == 0) return records;
            expect('#');
            const int id = integer();
            skip();
            expect('=');
            skip();
            Record record;
            if (peek() == '(') {
                // Complex entity: several typed parts in one instance, as
                // rational splines are written.
                ++pos_;
                for (skip(); peek() != ')'; skip()) {
                    Record part;
                    part.type = name();
                    skip();
                    part.args = list();
                    record.parts.push_back(std::move(part));
                }
                ++pos_;
            } else {
                record.type = name();
                skip();
                record.args = list();
            }
            skip();
            expect(';');
            records.emplace(id, std::move(record));
        }
        fail("the DATA section is not closed by ENDSEC");
    }

private:
    [[noreturn]] void error(const std::string& what) const {
        int line = 1;
        for (std::size_t i = 0; i < pos_ && i < src_.size(); ++i) line += src_[i] == '\n';
        fail("line " + std::to_string(line) + ": " + what);
    }
    char peek() const {
        if (pos_ >= src_.size()) error("unexpected end of file");
        return src_[pos_];
    }
    void expect(char c) {
        if (peek() != c) error(std::string("expected '") + c + "'");
        ++pos_;
    }
    void skip() {
        while (pos_ < src_.size()) {
            if (std::isspace(static_cast<unsigned char>(src_[pos_]))) {
                ++pos_;
            } else if (src_.compare(pos_, 2, "/*") == 0) {
                const std::size_t end = src_.find("*/", pos_ + 2);
                if (end == std::string::npos) error("unterminated comment");
                pos_ = end + 2;
            } else {
                break;
            }
        }
    }
    int integer() {
        const std::size_t start = pos_;
        while (pos_ < src_.size() && std::isdigit(static_cast<unsigned char>(src_[pos_]))) ++pos_;
        if (pos_ == start || pos_ - start > 9) error("expected an entity number");
        return std::atoi(src_.substr(start, pos_ - start).c_str());
    }
    std::string name() {
        const std::size_t start = pos_;
        while (pos_ < src_.size() &&
               (std::isalnum(static_cast<unsigned char>(src_[pos_])) || src_[pos_] == '_')) {
            ++pos_;
        }
        if (pos_ == start) error("expected an entity type");
        return src_.substr(start, pos_ - start);
    }
    std::vector<Value> list() {
        expect('(');
        std::vector<Value> items;
        skip();
        if (peek() == ')') {
            ++pos_;
            return items;
        }
        for (;;) {
            skip();
            items.push_back(value());
            skip();
            if (peek() == ',') {
                ++pos_;
                continue;
            }
            expect(')');
            return items;
        }
    }
    Value value() {
        Value v;
        const char c = peek();
        if (c == '#') {
            ++pos_;
            v.kind = Value::Ref;
            v.ref = integer();
        } else if (c == '$' || c == '*') {
            ++pos_;
        } else if (c == '\'') {
            v.kind = Value::String;
            for (++pos_;; ++pos_) {
                if (pos_ >= src_.size()) error("unterminated string");
                if (src_[pos_] == '\'') {
                    if (pos_ + 1 < src_.size() && src_[pos_ + 1] == '\'') {
                        ++pos_;  // doubled quote
                    } else {
                        break;
                    }
                }
                v.text += src_[pos_];
            }
            ++pos_;
        } else if (c == '.') {
            v.kind = Value::Enum;
            const std::size_t end = src_.find('.', pos_ + 1);
            if (end == std::string::npos) error("unterminated enumeration");
            v.text = src_.substr(pos_ + 1, end - pos_ - 1);
            pos_ = end + 1;
        } else if (c == '(') {
            v.kind = Value::List;
            v.items = list();
        } else if (std::isdigit(static_cast<unsigned char>(c)) || c == '-' || c == '+') {
            v.kind = Value::Number;
            const char* begin = src_.c_str() + pos_;
            char* end = nullptr;
            v.number = std::strtod(begin, &end);
            if (end == begin) error("malformed number");
            pos_ += static_cast<std::size_t>(end - begin);
        } else if (std::isalpha(static_cast<unsigned char>(c))) {
            v.kind = Value::Typed;
            v.text = name();
            skip();
            v.items = list();
        } else {
            error(std::string("unexpected character '") + c + "'");
        }
        return v;
    }

    const std::string& src_;
    std::size_t pos_ = 0;
};

// The B-spline curves and surfaces of a file (B_SPLINE_..._WITH_KNOTS, also
// rational ones written as complex entities, and unclamped knots).
bool isSplineCurve(const Record& r);
bool isSplineSurface(const Record& r);
nurbs::Curve splineCurve(const std::map<int, Record>& records, int id);
nurbs::Surface splineSurface(const std::map<int, Record>& records, int id);

}  // namespace cad::brep::detail
