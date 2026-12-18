/** @file /src/parser.cpp
 *  @brief Recursive-descent parser implementation for the CAS module
 *  @author hdkghc
 *  @version 0.1
 *  Copyright (C) 2026 hdkghc (peitongxin@outlook.com)

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */
#include "cas/parser.hpp"

namespace CAS {

void Parser::skipWs() {
    while (!eof() && (peek() == ' ' || peek() == '\t' || peek() == '\n' || peek() == '\r')) pos_++;
}

void Parser::fail(const std::string& msg) {
    if (err_.empty()) err_ = msg;
}

Exptree* Parser::parse(const std::string& src) {
    src_ = src;
    pos_ = 0;
    err_.clear();
    skipWs();
    Exptree* e = parseAssign();
    if (e && !eof()) {
        fail("unexpected trailing characters");
        freeTree(e);
        return nullptr;
    }
    return e;
}

Exptree* Parser::parseAssign() {
    Exptree* l = parseSum();
    if (!l) return nullptr;
    skipWs();
    if (peek() == '=') {
        pos_++;
        Exptree* r = parseAssign();
        if (!r) { freeTree(l); return nullptr; }
        return mkFunc("=", {l, r});
    }
    return l;
}

Exptree* Parser::parseSum() {
    Exptree* l = parseProduct();
    if (!l) return nullptr;
    for (;;) {
        skipWs();
        if (peek() == '+') {
            pos_++;
            Exptree* r = parseProduct();
            if (!r) { freeTree(l); return nullptr; }
            l = mkFunc(op::ADD, {l, r});
        } else if (peek() == '-') {
            pos_++;
            Exptree* r = parseProduct();
            if (!r) { freeTree(l); return nullptr; }
            l = mkFunc(op::SUB, {l, r});
        } else {
            return l;
        }
    }
}

Exptree* Parser::parseProduct() {
    Exptree* l = parseUnary();
    if (!l) return nullptr;
    for (;;) {
        skipWs();
        if (peek() == '*') {
            pos_++;
            Exptree* r = parseUnary();
            if (!r) { freeTree(l); return nullptr; }
            l = mkFunc(op::MUL, {l, r});
        } else if (peek() == '/') {
            pos_++;
            Exptree* r = parseUnary();
            if (!r) { freeTree(l); return nullptr; }
            l = mkFunc(op::DIV, {l, r});
        } else if (peek() == '(' ||
                   (!eof() && (isalpha((unsigned char)peek()) || peek() == '_') && l->t != Exptree::T::Null)) {
            // implicit multiplication: 2x, 3(x+1), x y  (but not 2-3!)
            Exptree* r = parseUnary();
            if (!r) { freeTree(l); return nullptr; }
            l = mkFunc(op::MUL, {l, r});
        } else if (!eof() && isdigit((unsigned char)peek()) && l->t == Exptree::T::Var) {
            // case like x2 parsed as single ident; handled in ident scan, unreachable
            return l;
        } else {
            return l;
        }
    }
}

Exptree* Parser::parseUnary() {
    skipWs();
    if (peek() == '-') {
        pos_++;
        Exptree* a = parseUnary();
        if (!a) return nullptr;
        return mkFunc(op::NEG, {a});
    }
    if (peek() == '+') {
        // a quoted '+' is a string literal (direction marker), not a unary plus
        size_t save = pos_;
        pos_++;
        skipWs();
        if (peek() == '"' || peek() == '\'') {
            pos_ = save;
            return parsePower();
        }
        pos_ = save;
        pos_++;  // consume the '+'
        return parseUnary();
    }
    return parsePower();
}

Exptree* Parser::parsePower() {
    Exptree* base = parseAtom();
    if (!base) return nullptr;
    skipWs();
    if (peek() == '^') {
        pos_++;
        Exptree* e = parseUnary();  // right associative, allows 2^-x
        if (!e) { freeTree(base); return nullptr; }
        return mkFunc(op::POW, {base, e});
    }
    return base;
}

Exptree* Parser::parseNumber() {
    size_t start = pos_;
    while (!eof() && isdigit((unsigned char)peek())) pos_++;
    bool isFrac = false;
    if (peek() == '.') {
        isFrac = true;
        pos_++;
        while (!eof() && isdigit((unsigned char)peek())) pos_++;
    }
    std::string s = src_.substr(start, pos_ - start);
    if (s.empty() || s == ".") {
        fail("bad number");
        return nullptr;
    }
    if (!isFrac) {
        BigInt v(s);
        return mkNum(Rational(std::move(v)));
    }
    // decimal -> exact fraction
    size_t dot = s.find('.');
    std::string ip = s.substr(0, dot), fp = s.substr(dot + 1);
    BigInt whole(ip.empty() ? std::string("0") : ip);
    if (fp.empty()) return mkNum(Rational(std::move(whole)));
    BigInt fracNum(fp);
    BigInt scale = BigInt(10).pow(BigInt((int64_t)fp.size()));
    // value = whole + fracNum/scale
    Rational r(std::move(whole) * scale + fracNum, scale);
    return mkNum(r);
}

Exptree* Parser::parseIdent() {
    size_t start = pos_;
    while (!eof() && (isalnum((unsigned char)peek()) || peek() == '_')) pos_++;
    std::string name = src_.substr(start, pos_ - start);
    if (name.empty()) {
        fail("expected identifier");
        return nullptr;
    }
    // infinity / not-a-number literals (Maxima style: inf, %inf, nan)
    {
        std::string low = name;
        for (char& c : low) c = (char)tolower((unsigned char)c);
        // Maxima spells the natural logarithm "log"; keep one internal name
        if (low == "log") name = op::LN;
        std::string key = low;
        if (!key.empty() && key[0] == '%') key = key.substr(1);
        bool neg = false;
        if (key == "+inf") { key = "inf"; }
        else if (key == "-inf") { key = "inf"; neg = true; }
        if (key == "inf" || key == "infinity") {
            Rational v;
            v.num.setInf();
            if (neg) v.num = -v.num;
            return mkNum(v);
        }
        if (key == "nan") {
            Rational v;
            v.num.setNaN();
            return mkNum(v);
        }
    }
    skipWs();
    if (peek() == '(') {
        // function call
        pos_++;
        std::vector<Exptree*> args;
        skipWs();
        if (peek() == ')') {
            pos_++;
            return mkFuncVec(name, {});
        }
        for (;;) {
            Exptree* a = parseAssign();
            if (!a) {
                for (Exptree* x : args) freeTree(x);
                return nullptr;
            }
            args.push_back(a);
            skipWs();
            if (peek() == ',') {
                pos_++;
                continue;
            }
            if (peek() == ')') {
                pos_++;
                return mkFuncVec(name, std::move(args));
            }
            fail("expected , or ) in argument list");
            for (Exptree* x : args) freeTree(x);
            return nullptr;
        }
    }
    return mkVar(name);
}

Exptree* Parser::parseAtom() {
    skipWs();
    if (eof()) {
        fail("unexpected end of input");
        return nullptr;
    }
    if (peek() == '(') {
        pos_++;
        Exptree* e = parseAssign();
        if (!e) return nullptr;
        skipWs();
        if (peek() != ')') {
            fail("missing )");
            freeTree(e);
            return nullptr;
        }
        pos_++;
        return e;
    }
    if (peek() == '[') {
        // list literal: [a, b, c]  (vector / matrix row in Maxima style)
        pos_++;
        std::vector<Exptree*> elems;
        skipWs();
        if (peek() == ']') {
            pos_++;
            return mkFuncVec(op::LIST, {});
        }
        for (;;) {
            Exptree* a = parseAssign();
            if (!a) {
                for (Exptree* x : elems) freeTree(x);
                return nullptr;
            }
            elems.push_back(a);
            skipWs();
            if (peek() == ',') {
                pos_++;
                continue;
            }
            if (peek() == ']') {
                pos_++;
                return mkFuncVec(op::LIST, std::move(elems));
            }
            fail("expected , or ] in list");
            for (Exptree* x : elems) freeTree(x);
            return nullptr;
        }
    }
    if (isdigit((unsigned char)peek()) || peek() == '.') return parseNumber();
    if (peek() == '"' || peek() == '\'') {
        // string literal: used for direction markers such as lim(f,x,0,"+")
        char quote = (char)peek();
        pos_++;
        size_t start = pos_;
        while (!eof() && peek() != quote) pos_++;
        if (eof()) {
            fail("unterminated string literal");
            return nullptr;
        }
        std::string text = src_.substr(start, pos_ - start);
        pos_++;  // closing quote
        return mkVar(text);
    }
    if (peek() == '%') {
        // Maxima-style prefixed literal: %inf, %nan, %pi, %e
        pos_++;
        size_t start = pos_;
        while (!eof() && (isalnum((unsigned char)peek()) || peek() == '_')) pos_++;
        std::string name = src_.substr(start, pos_ - start);
        if (name == "inf" || name == "infinity") {
            Rational v;
            v.num.setInf();
            return mkNum(v);
        }
        if (name == "nan") {
            Rational v;
            v.num.setNaN();
            return mkNum(v);
        }
        if (name == "pi") return mkVar("pi");
        if (name == "e") return mkVar("e");
        fail("unknown % literal");
        return nullptr;
    }
    if (isalpha((unsigned char)peek()) || peek() == '_') return parseIdent();
    fail("unexpected character");
    return nullptr;
}

} // namespace CAS
