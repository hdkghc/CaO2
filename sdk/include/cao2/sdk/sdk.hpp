/** @file include/cao2/sdk/sdk.hpp
 *  @brief CaO2 complex-program SDK — interface contract only (no implementation)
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
#ifndef CAO2_SDK_HPP_
#define CAO2_SDK_HPP_

/*
 * ============================================================================
 *  IMPORTANT — INTERFACE ONLY, NO IMPLEMENTATION, NOT LINKABLE
 * ----------------------------------------------------------------------------
 *  This header is a *contract*. It declares the host functions that a complex
 *  CaO2 program may call. There is deliberately NO .cpp and NO library here:
 *  a program built against this SDK is compiled to ASM, and the ASM is
 *  translated/executed by the VM living in the GD32 firmware (GD32/vm/).
 *
 *  The GD32 side resolves these host calls (CALL func_id) at run time — see
 *  GD32/vm/ASM_SPEC.md for the func_id table. Do not try to link this SDK into
 *  a host executable; it will fail by design.
 *
 *  Simple calculations do NOT use this SDK: class-Maxima expressions are fed
 *  directly to the CAS engine (RT1011/cas) via Parser -> simplify.
 * ============================================================================
 */

#ifdef __cplusplus
extern "C" {
#endif

/* ---- compute core host calls (resolved by GD32 VM) --------------------- */
/// evaluate a class-Maxima expression string, write printed result to out (N bytes)
int cao2_cas_eval(const char* expr, char* out, int N);
/// generic numeric compute-module call: module name + function + double args
double cao2_compute(const char* module, const char* func, const double* args, int n);

/* ---- display / UI (GD32 side) ------------------------------------------ */
void cao2_print(const char* text);
void cao2_plot(const double* xs, const double* ys, int n);

/* ---- storage ------------------------------------------------------------ */
int  cao2_save(const char* name, const char* data);   // 0 on success
int  cao2_load(const char* name, char* out, int N);   // bytes read, <0 on error

/* ---- extended hardware: ADC / IIC (描述文件规范见 spec/) ---------------- */
/// read one ADC channel (channel numbering per spec/adc_schema.md)
double cao2_adc_read(int channel);
/// IIC transaction (device/reg per spec/iic_schema.md); returns 0 on success
int  cao2_iic_write(int dev, int reg, const unsigned char* data, int n);
int  cao2_iic_read (int dev, int reg, unsigned char* out, int n);

#ifdef __cplusplus
} // extern "C"
#endif

#endif // CAO2_SDK_HPP_
