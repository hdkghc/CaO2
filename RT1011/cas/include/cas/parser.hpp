/** @file /include/cas/parser.hpp
 *  @brief Infix text parser producing expression trees for the CAS module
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
#ifndef _CAS_PARSER_HPP_
#define _CAS_PARSER_HPP_

#include <string>

#include "cas/exptree.hpp"

namespace CAS {

/**
 *  @class Parser
 *  @brief Recursive-descent infix parser: text -> AST.
 *  @details Grammar (precedence low to high):
 *             1.  =            (right)
 *             2.  + -          (left)
 *             3.  * /          (left)
 *             4.  implicit multiplication (2x, 2(x+1), a b)
 *             5.  unary -      (right)
 *             6.  ^            (right)
 *             7.  atoms: number, variable, function call, (expr)
 *           Decimals are converted to exact fractions (0.5 -> 1/2).
 *           On error parse() returns nullptr; getError() explains why.
 */
class Parser {
    public:
        Exptree* parse(const std::string& src);
        const std::string& getError() const { return err_; }

    private:
        std::string src_;
        size_t pos_ = 0;
        std::string err_;

        bool eof() const { return pos_ >= src_.size(); }
        char peek() const { return eof() ? '\0' : src_[pos_]; }
        void skipWs();
        Exptree* parseAssign();
        Exptree* parseSum();
        Exptree* parseProduct();
        Exptree* parseUnary();
        Exptree* parsePower();
        Exptree* parseAtom();
        Exptree* parseNumber();
        Exptree* parseIdent();
        void fail(const std::string& msg);
};

} // namespace CAS

#endif // _CAS_PARSER_HPP_
