
svd_angles_final_noinline.o:     file format elf32-littlearm


Disassembly of section .text:

00000000 <compute_pla_arctan>:
   0:	b359      	cbz	r1, 5a <compute_pla_arctan+0x5a>                    @ if a==0 (denominator), skip to PI/2 shortcut
   2:	02c0      	lsls	r0, r0, #11                                       @ o <<= 11  (shift numerator into Q11 fixed point)
   4:	b500      	push	{lr}                                              @ save return address
   6:	fb90 f0f1 	sdiv	r0, r0, r1                                        @ x = o / a  (Q11 ratio o/a)
   a:	f8df c058 	ldr.w	ip, [pc, #88]	@ 64 <compute_pla_arctan+0x64>      @ ip = PC-relative literal (offset to breakpoint tables)
   e:	b200      	sxth	r0, r0                                            @ sign-extend x to 16 bits
  10:	ea80 73e0 	eor.w	r3, r0, r0, asr #31                               @ begin |x|: r3 = x ^ (x>>31)
  14:	eba3 73e0 	sub.w	r3, r3, r0, asr #31                               @ r3 -= (x>>31): r3 = |x|
  18:	44fc      	add	ip, pc                                              @ ip = actual address of breakpoint tables (PC-relative fixup)
  1a:	b21b      	sxth	r3, r3                                            @ sign-extend ax = |x|
  1c:	4661      	mov	r1, ip                                              @ r1 = breakpoint-table base address
  1e:	ea4f 2e23 	mov.w	lr, r3, asr #8                                    @ i = ax >> 8  (raw table index)
  22:	f1be 0f07 	cmp.w	lr, #7                                            @ compare i to 7
  26:	bfa8      	it	ge                                                  @ predicate next instr on i>=7
  28:	f04f 0e07 	movge.w	lr, #7                                          @ clamp: i = 7  (only if i>=7)
  2c:	2800      	cmp	r0, #0                                              @ test sign of x (for negate-if-negative later)
  2e:	eb0c 0c4e 	add.w	ip, ip, lr, lsl #1                                @ ip = &bp_slope[i]  (table_base + i*2)
  32:	f931 101e 	ldrsh.w	r1, [r1, lr, lsl #1]                            @ r1 = bp_x[i]  (breakpoint x-coordinate)
  36:	f9bc e018 	ldrsh.w	lr, [ip, #24]                                   @ lr = bp_slope[i]  (breakpoint slope)
  3a:	eba3 0101 	sub.w	r1, r3, r1                                        @ r1 = ax - bp_x[i]  (delta past the breakpoint)
  3e:	fb0e f101 	mul.w	r1, lr, r1                                        @ r1 = bp_slope[i] * delta
  42:	f8bc 3028 	ldrh.w	r3, [ip, #40]	@ 0x28                            @ r3 = bp_y[i]  (breakpoint y-coordinate)
  46:	eb03 23e1 	add.w	r3, r3, r1, asr #11                               @ r3 = bp_y[i] + (slope*delta >> 11)  (interpolated theta)
  4a:	b29b      	uxth	r3, r3                                            @ zero-extend interpolated result
  4c:	bfbc      	itt	lt                                                  @ predicate next 2 instrs on x<0
  4e:	425b      	neglt	r3, r3                                            @ negate result (only if x<0)
  50:	b29b      	uxthlt	r3, r3                                          @ re-zero-extend after negate (only if x<0)
  52:	b21b      	sxth	r3, r3                                            @ sign-extend final theta value
  54:	8013      	strh	r3, [r2, #0]                                      @ *theta = r3  (store through output pointer)
  56:	f85d fb04 	ldr.w	pc, [sp], #4                                      @ pop return address into pc (function return)
  5a:	f44f 6349 	mov.w	r3, #3216	@ 0xc90                              @ theta = PI_OVER_2  (a==0 shortcut)
  5e:	8013      	strh	r3, [r2, #0]                                      @ *theta = PI/2
  60:	4770      	bx	lr                                                  @ return
  62:	bf00      	nop                                                     @ alignment padding
  64:	00000048 	.word	0x00000048                                          @ literal pool: PC-relative constant for breakpoint table address

00000068 <compute_taylor_sine>:
  68:	fb01 f301 	mul.w	r3, r1, r1                                        @ x2 = x * x
  6c:	b500      	push	{lr}                                              @ save return address
  6e:	f642 2eab 	movw	lr, #10923	@ 0x2aab                              @ load coefficient for the x^3/6 term
  72:	12db      	asrs	r3, r3, #11                                       @ x2 >>= 11  (Q11 rescale after multiply)
  74:	fb03 fc01 	mul.w	ip, r3, r1                                        @ ip = x2 * x  (unshifted x^3)
  78:	ea4f 2cec 	mov.w	ip, ip, asr #11                                   @ x3 = ip >> 11  (Q11 rescale: x3 = qmul(x2,x))
  7c:	fb03 f20c 	mul.w	r2, r3, ip                                        @ r2 = x2 * x3  (unshifted x^5)
  80:	fb0e fc0c 	mul.w	ip, lr, ip                                        @ ip = 10923 * x3  (numerator of x^3/6 term)
  84:	12d2      	asrs	r2, r2, #11                                       @ x5 = r2 >> 11  (Q11 rescale: x5 = qmul(x3,x2))
  86:	fb02 f303 	mul.w	r3, r2, r3                                        @ r3 = x5 * x2  (unshifted x^7)
  8a:	eba1 412c 	sub.w	r1, r1, ip, asr #16                               @ result = x - (10923*x3 >> 16)  (subtract x^3/6 term)
  8e:	f242 2c22 	movw	ip, #8738	@ 0x2222                             @ load coefficient for the x^5/120 term
  92:	fb0c f202 	mul.w	r2, ip, r2                                        @ r2 = 8738 * x5  (numerator of x^5/120 term)
  96:	12db      	asrs	r3, r3, #11                                       @ x7 = r3 >> 11  (Q11 rescale: x7 = qmul(x5,x2))
  98:	f640 5c01 	movw	ip, #3329	@ 0xd01                              @ load coefficient for the x^7/5040 term
  9c:	fb0c f303 	mul.w	r3, ip, r3                                        @ r3 = 3329 * x7  (numerator of x^7/5040 term)
  a0:	eb01 5122 	add.w	r1, r1, r2, asr #20                               @ result += (8738*x5 >> 20)  (add x^5/120 term)
  a4:	eba1 6123 	sub.w	r1, r1, r3, asr #24                               @ result -= (3329*x7 >> 24)  (subtract x^7/5040 term)
  a8:	8001      	strh	r1, [r0, #0]                                      @ *sx = result  (store sine result through output pointer)
  aa:	f85d fb04 	ldr.w	pc, [sp], #4                                      @ pop return address into pc (function return)
  ae:	bf00      	nop                                                     @ alignment padding

000000b0 <compute_taylor_cosine>:
  b0:	fb01 f101 	mul.w	r1, r1, r1                                        @ x2 = x * x
  b4:	b500      	push	{lr}                                              @ save return address
  b6:	f640 2eab 	movw	lr, #2731	@ 0xaab                              @ load coefficient for the x^4/24 term
  ba:	12cb      	asrs	r3, r1, #11                                       @ x2 = r1 >> 11  (Q11 rescale, kept in r3)
  bc:	f44f 6cb6 	mov.w	ip, #1456	@ 0x5b0                              @ load coefficient for the x^6/720 term
  c0:	fb03 f203 	mul.w	r2, r3, r3                                        @ r2 = x2 * x2  (unshifted x^4)
  c4:	1309      	asrs	r1, r1, #12                                       @ r1 = x2raw >> 12  (extra shift, prep for the 1 - x^2/2 term)
  c6:	12d2      	asrs	r2, r2, #11                                       @ x4 = r2 >> 11  (Q11 rescale: x4 = qmul(x2,x2))
  c8:	f5c1 6100 	rsb	r1, r1, #2048	@ 0x800                            @ result = 1.0 - x^2/2  (Q11: 2048 - r1)
  cc:	fb02 f303 	mul.w	r3, r2, r3                                        @ r3 = x4 * x2  (unshifted x^6)
  d0:	fb0e f202 	mul.w	r2, lr, r2                                        @ r2 = 2731 * x4  (numerator of x^4/24 term)
  d4:	12db      	asrs	r3, r3, #11                                       @ x6 = r3 >> 11  (Q11 rescale: x6 = qmul(x4,x2))
  d6:	fb0c f303 	mul.w	r3, ip, r3                                        @ r3 = 1456 * x6  (numerator of x^6/720 term)
  da:	eb01 4122 	add.w	r1, r1, r2, asr #16                               @ result += (2731*x4 >> 16)  (add x^4/24 term)
  de:	eba1 5123 	sub.w	r1, r1, r3, asr #20                               @ result -= (1456*x6 >> 20)  (subtract x^6/720 term)
  e2:	8001      	strh	r1, [r0, #0]                                      @ *cx = result  (store cosine result through output pointer)
  e4:	f85d fb04 	ldr.w	pc, [sp], #4                                      @ pop return address into pc (function return)

000000e8 <compute_rotation_factors>:
  e8:	b289      	uxth	r1, r1                                            
  ea:	b292      	uxth	r2, r2                                            
  ec:	e92d 47f0 	stmdb	sp!, {r4, r5, r6, r7, r8, r9, sl, lr}             @ save callee-saved regs + return address
  f0:	b29b      	uxth	r3, r3                                            
  f2:	1854      	adds	r4, r2, r1                                        @ num_sum = c + b
  f4:	b082      	sub	sp, #8                                              @ reserve 8 bytes of scratch stack space (theta_sum,theta_diff)
  f6:	1a52      	subs	r2, r2, r1                                        @ num_diff = c - b
  f8:	b281      	uxth	r1, r0                                            
  fa:	1a58      	subs	r0, r3, r1                                        @ den_sum = d - a
  fc:	b224      	sxth	r4, r4                                            @ sign-extend num_sum
 fe:	440b      	add	r3, r1                                              @ den_diff = d + a  (in place: r3 += r1)
 100:	b200      	sxth	r0, r0                                            @ sign-extend den_sum
 102:	b215      	sxth	r5, r2                                            @ sign-extend num_diff
 104:	b21e      	sxth	r6, r3                                            @ sign-extend den_diff
 106:	ea84 72e4 	eor.w	r2, r4, r4, asr #31                               @ begin |num_sum| helper: r2 = num_sum ^ (num_sum>>31)
 10a:	ea80 73e0 	eor.w	r3, r0, r0, asr #31                               @ begin |den_sum| helper: r3 = den_sum ^ (den_sum>>31)
 10e:	eba2 72e4 	sub.w	r2, r2, r4, asr #31                               @ r2 = |num_sum|
 112:	eba3 73e0 	sub.w	r3, r3, r0, asr #31                               @ r3 = |den_sum|
 116:	b212      	sxth	r2, r2                                            @ sign-extend |num_sum|
 118:	b21b      	sxth	r3, r3                                            @ sign-extend |den_sum|
 11a:	429a      	cmp	r2, r3                                              @ compare |num_sum| vs |den_sum|  (theta_sum swap test)
 11c:	e9dd a90a 	ldrd	sl, r9, [sp, #40]	@ 0x28                          @ load cl,sl output-pointer args passed on caller's stack
 120:	e9dd 870c 	ldrd	r8, r7, [sp, #48]	@ 0x30                          @ load cr,sr output-pointer args passed on caller's stack
 124:	dd37      	ble.n	196 <compute_rotation_factors+0xae>               @ if |num_sum|<=|den_sum|, take DIRECT path for theta_sum
 126:	4621      	mov	r1, r4                                              @ [SWAPPED] r1 = num_sum  (2nd arg to arctan)
 128:	aa01      	add	r2, sp, #4                                          @ r2 = &scratch0  (3rd arg: theta output ptr)
 12a:	f7ff ff69 	bl	0 <compute_pla_arctan>                              @ scratch0 = compute_pla_arctan(den_sum, num_sum)  (swapped args)
 12e:	f8bd 4004 	ldrh.w	r4, [sp, #4]                                    @ r4 = raw arctan result
 132:	f5c4 6449 	rsb	r4, r4, #3216	@ 0xc90                            @ theta_sum = PI/2 - raw  (undo the arg swap)
 136:	b224      	sxth	r4, r4                                            @ sign-extend theta_sum
 138:	f8ad 4004 	strh.w	r4, [sp, #4]                                    @ store finalized theta_sum back to scratch stack slot
 13c:	ea86 72e6 	eor.w	r2, r6, r6, asr #31                               @ begin |den_diff| helper: r2 = den_diff ^ (den_diff>>31)
 140:	ea85 73e5 	eor.w	r3, r5, r5, asr #31                               @ begin |num_diff| helper: r3 = num_diff ^ (num_diff>>31)
 144:	eba2 72e6 	sub.w	r2, r2, r6, asr #31                               @ r2 = |den_diff|
 148:	eba3 73e5 	sub.w	r3, r3, r5, asr #31                               @ r3 = |num_diff|
 14c:	b212      	sxth	r2, r2                                            @ sign-extend |den_diff|
 14e:	b21b      	sxth	r3, r3                                            @ sign-extend |num_diff|
 150:	429a      	cmp	r2, r3                                              @ compare |den_diff| vs |num_diff|  (theta_diff swap test)
 152:	da28      	bge.n	1a6 <compute_rotation_factors+0xbe>               @ if |den_diff|>=|num_diff| (num<=den), take DIRECT path
 154:	4629      	mov	r1, r5                                              @ [SWAPPED] r1 = num_diff  (2nd arg to arctan)
 156:	4630      	mov	r0, r6                                              @ r0 = den_diff  (1st arg to arctan)
 158:	f10d 0206 	add.w	r2, sp, #6                                        @ r2 = &scratch1  (3rd arg: theta output ptr)
 15c:	f7ff ff50 	bl	0 <compute_pla_arctan>                              @ scratch1 = compute_pla_arctan(den_diff, num_diff)  (swapped args)
 160:	f8bd 3006 	ldrh.w	r3, [sp, #6]                                    @ r3 = raw arctan result
 164:	f5c3 6349 	rsb	r3, r3, #3216	@ 0xc90                            @ theta_diff = PI/2 - raw  (undo the arg swap)
 168:	b21b      	sxth	r3, r3                                            @ sign-extend theta_diff
 16a:	1ae5      	subs	r5, r4, r3                                        @ numerator of theta_l = theta_sum - theta_diff
 16c:	4650      	mov	r0, sl                                              @ r0 = cl output pointer  (1st arg to cosine)
 16e:	441c      	add	r4, r3                                              @ numerator of theta_r = theta_sum + theta_diff  (r4 += r3)
 170:	106d      	asrs	r5, r5, #1                                        @ theta_l = (theta_sum-theta_diff) >> 1
 172:	1064      	asrs	r4, r4, #1                                        @ theta_r = (theta_sum+theta_diff) >> 1
 174:	4629      	mov	r1, r5                                              @ r1 = theta_l  (2nd arg to cosine)
 176:	f7ff ff9b 	bl	b0 <compute_taylor_cosine>                          @ *cl = cos(theta_l)
 17a:	4629      	mov	r1, r5                                              @ r1 = theta_l  (2nd arg to sine)
 17c:	4648      	mov	r0, r9                                              @ r0 = sl output pointer  (1st arg to sine)
 17e:	f7ff ff73 	bl	68 <compute_taylor_sine>                            @ *sl = sin(theta_l)
 182:	4621      	mov	r1, r4                                              @ r1 = theta_r  (2nd arg to cosine)
 184:	4640      	mov	r0, r8                                              @ r0 = cr output pointer  (1st arg to cosine)
 186:	f7ff ff93 	bl	b0 <compute_taylor_cosine>                          @ *cr = cos(theta_r)
 18a:	4621      	mov	r1, r4                                              @ r1 = theta_r  (2nd arg to sine)
 18c:	4638      	mov	r0, r7                                              @ r0 = sr output pointer  (1st arg to sine)
 18e:	b002      	add	sp, #8                                              @ release scratch stack space
 190:	e8bd 47f0 	ldmia.w	sp!, {r4, r5, r6, r7, r8, r9, sl, lr}           @ restore callee-saved regs + return address
 194:	e768      	b.n	68 <compute_taylor_sine>                            @ tail call: *sr = sin(theta_r), then return to our caller
 196:	4601      	mov	r1, r0                                              @ [DIRECT, theta_sum] r1 = den_sum  (2nd arg to arctan)
 198:	aa01      	add	r2, sp, #4                                          @ r2 = &scratch0  (3rd arg: theta output ptr)
 19a:	4620      	mov	r0, r4                                              @ r0 = num_sum  (1st arg to arctan)
 19c:	f7ff ff30 	bl	0 <compute_pla_arctan>                              @ scratch0 = compute_pla_arctan(num_sum, den_sum)  (direct args)
 1a0:	f9bd 4004 	ldrsh.w	r4, [sp, #4]                                    @ theta_sum = result  (already correctly signed, no PI/2 correction needed)
 1a4:	e7ca      	b.n	13c <compute_rotation_factors+0x54>                 @ jump back up to continue with theta_diff
 1a6:	4631      	mov	r1, r6                                              @ [DIRECT, theta_diff] r1 = den_diff  (2nd arg to arctan)
 1a8:	4628      	mov	r0, r5                                              @ r0 = num_diff  (1st arg to arctan)
 1aa:	f10d 0206 	add.w	r2, sp, #6                                        @ r2 = &scratch1  (3rd arg: theta output ptr)
 1ae:	f7ff ff27 	bl	0 <compute_pla_arctan>                              @ scratch1 = compute_pla_arctan(num_diff, den_diff)  (direct args)
 1b2:	f9bd 3006 	ldrsh.w	r3, [sp, #6]                                    @ theta_diff = result  (already correctly signed, no PI/2 correction needed)
 1b6:	e7d8      	b.n	16a <compute_rotation_factors+0x82>                 @ jump back down to continue with theta_l/theta_r
