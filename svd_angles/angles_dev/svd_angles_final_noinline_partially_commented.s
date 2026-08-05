
svd_angles_final_noinline.o:     file format elf32-littlearm


Disassembly of section .text:

00000000 <compute_pla_arctan>:
   0:	b331      	cbz	r1, 50 <compute_pla_arctan+0x50>                  @ if a==0 (denominator), skip to PI/2 shortcut                                  
   2:	02c0      	lsls	r0, r0, #11                                     @ o <<= 11  (shift numerator into Q11 fixed point)
   4:	b500      	push	{lr}                                            @ save return address
   6:	fb90 f1f1 	sdiv	r1, r0, r1                                      @ x = o / a  (Q11 ratio o/a)
   a:	ea81 73e1 	eor.w	r3, r1, r1, asr #31                             @ begin |x|: r3 = x ^ (x>>31)
   e:	eba3 73e1 	sub.w	r3, r3, r1, asr #31                             @ r3 -= (x>>31): r3 = |x|
  12:	f8df c044 	ldr.w	ip, [pc, #68]	@ 58 <compute_pla_arctan+0x58>    @ ip = PC-relative literal (offset to breakpoint tables)
  16:	ea4f 2e23 	mov.w	lr, r3, asr #8                                  @ i = ax >> 8  (raw table index)
  1a:	44fc      	add	ip, pc                                            @ ip = actual address of breakpoint tables (PC-relative fixup)
  1c:	f1be 0f07 	cmp.w	lr, #7                                          @ compare i to 7
  20:	bfa8      	it	ge                                                @ predicate next instr on i>=7
  22:	f04f 0e07 	movge.w	lr, #7                                        @ clamp: i = 7  (only if i>=7)
  26:	4660      	mov	r0, ip                                            @ r0 = breakpoint-table base address
  28:	2900      	cmp	r1, #0                                            @ test sign of x (for negate-if-negative later)
  2a:	eb0c 0c4e 	add.w	ip, ip, lr, lsl #1                              @ ip = &bp_slope[i]  (table_base + i*2)
  2e:	f930 001e 	ldrsh.w	r0, [r0, lr, lsl #1]                          @ r0 = bp_x[i]  (breakpoint x-coordinate)
  32:	f9bc e018 	ldrsh.w	lr, [ip, #24]                                 @ lr = bp_slope[i]  (breakpoint slope)
  36:	eba3 0300 	sub.w	r3, r3, r0                                      @ r3 = ax - bp_x[i]  (delta past the breakpoint)
  3a:	fb0e f303 	mul.w	r3, lr, r3                                      @ r3 = bp_slope[i] * delta
  3e:	f9bc 0028 	ldrsh.w	r0, [ip, #40]	@ 0x28                          @ r0 = bp_y[i]  (breakpoint y-coordinate)
  42:	eb00 23e3 	add.w	r3, r0, r3, asr #11                             @ r3 = bp_y[i] + (slope*delta >> 11)  (interpolated theta)
  46:	bfb8      	it	lt                                                @ predicate next instr on x<0
  48:	425b      	neglt	r3, r3                                          @ negate result (only if x<0)
  4a:	6013      	str	r3, [r2, #0]                                      @ *theta = r3  (store through output pointer)
  4c:	f85d fb04 	ldr.w	pc, [sp], #4                                    @ pop return address into pc (function return)
  50:	f44f 6349 	mov.w	r3, #3216	@ 0xc90                            @ theta = PI_OVER_2  (a==0 shortcut)
  54:	6013      	str	r3, [r2, #0]                                      @ *theta = r3  (store through output pointer)
  56:	4770      	bx	lr                                                @ return
  58:	0000003a 	.word	0x0000003a                                        @ literal pool: PC-relative constant for breakpoint table address

0000005c <compute_taylor_sine>:
  5c:	fb01 f301 	mul.w	r3, r1, r1
  60:	b500      	push	{lr}
  62:	f642 2eab 	movw	lr, #10923	@ 0x2aab
  66:	12db      	asrs	r3, r3, #11
  68:	fb03 fc01 	mul.w	ip, r3, r1
  6c:	ea4f 2cec 	mov.w	ip, ip, asr #11
  70:	fb03 f20c 	mul.w	r2, r3, ip
  74:	fb0e fc0c 	mul.w	ip, lr, ip
  78:	12d2      	asrs	r2, r2, #11
  7a:	fb02 f303 	mul.w	r3, r2, r3
  7e:	eba1 412c 	sub.w	r1, r1, ip, asr #16
  82:	f242 2c22 	movw	ip, #8738	@ 0x2222
  86:	fb0c f202 	mul.w	r2, ip, r2
  8a:	12db      	asrs	r3, r3, #11
  8c:	f640 5c01 	movw	ip, #3329	@ 0xd01
  90:	fb0c f303 	mul.w	r3, ip, r3
  94:	eb01 5122 	add.w	r1, r1, r2, asr #20
  98:	eba1 6123 	sub.w	r1, r1, r3, asr #24
  9c:	6001      	str	r1, [r0, #0]
  9e:	f85d fb04 	ldr.w	pc, [sp], #4
  a2:	bf00      	nop

000000a4 <compute_taylor_cosine>:
  a4:	fb01 f101 	mul.w	r1, r1, r1
  a8:	f640 2cab 	movw	ip, #2731	@ 0xaab
  ac:	12cb      	asrs	r3, r1, #11
  ae:	fb03 f203 	mul.w	r2, r3, r3
  b2:	1309      	asrs	r1, r1, #12
  b4:	12d2      	asrs	r2, r2, #11
  b6:	f5c1 6100 	rsb	r1, r1, #2048	@ 0x800
  ba:	fb02 f303 	mul.w	r3, r2, r3
  be:	fb0c f202 	mul.w	r2, ip, r2
  c2:	12db      	asrs	r3, r3, #11
  c4:	f44f 6cb6 	mov.w	ip, #1456	@ 0x5b0
  c8:	fb0c f303 	mul.w	r3, ip, r3
  cc:	eb01 4122 	add.w	r1, r1, r2, asr #16
  d0:	eba1 5123 	sub.w	r1, r1, r3, asr #20
  d4:	6001      	str	r1, [r0, #0]
  d6:	4770      	bx	lr

000000d8 <compute_rotation_factors>:
  d8:	b570      	push	{r4, r5, r6, lr}
  da:	4604      	mov	r4, r0
  dc:	1a55      	subs	r5, r2, r1
  de:	b086      	sub	sp, #24
  e0:	1850      	adds	r0, r2, r1
  e2:	1b1a      	subs	r2, r3, r4
  e4:	191e      	adds	r6, r3, r4
  e6:	ea80 71e0 	eor.w	r1, r0, r0, asr #31
  ea:	ea82 73e2 	eor.w	r3, r2, r2, asr #31
  ee:	eba1 71e0 	sub.w	r1, r1, r0, asr #31
  f2:	eba3 73e2 	sub.w	r3, r3, r2, asr #31
  f6:	4299      	cmp	r1, r3
  f8:	dd3c      	ble.n	174 <compute_rotation_factors+0x9c>
  fa:	4601      	mov	r1, r0
  fc:	4610      	mov	r0, r2
  fe:	466a      	mov	r2, sp
 100:	f7ff ff7e 	bl	0 <compute_pla_arctan>
 104:	9c00      	ldr	r4, [sp, #0]
 106:	f5c4 6449 	rsb	r4, r4, #3216	@ 0xc90
 10a:	9400      	str	r4, [sp, #0]
 10c:	ea85 72e5 	eor.w	r2, r5, r5, asr #31
 110:	ea86 73e6 	eor.w	r3, r6, r6, asr #31
 114:	eba2 72e5 	sub.w	r2, r2, r5, asr #31
 118:	eba3 73e6 	sub.w	r3, r3, r6, asr #31
 11c:	429a      	cmp	r2, r3
 11e:	dd2f      	ble.n	180 <compute_rotation_factors+0xa8>
 120:	4629      	mov	r1, r5
 122:	4630      	mov	r0, r6
 124:	aa01      	add	r2, sp, #4
 126:	f7ff ff6b 	bl	0 <compute_pla_arctan>
 12a:	9b01      	ldr	r3, [sp, #4]
 12c:	f5c3 6349 	rsb	r3, r3, #3216	@ 0xc90
 130:	1ae5      	subs	r5, r4, r3
 132:	a802      	add	r0, sp, #8
 134:	441c      	add	r4, r3
 136:	106d      	asrs	r5, r5, #1
 138:	1064      	asrs	r4, r4, #1
 13a:	4629      	mov	r1, r5
 13c:	f7ff ffb2 	bl	a4 <compute_taylor_cosine>
 140:	4629      	mov	r1, r5
 142:	a803      	add	r0, sp, #12
 144:	f7ff ff8a 	bl	5c <compute_taylor_sine>
 148:	4621      	mov	r1, r4
 14a:	a804      	add	r0, sp, #16
 14c:	f7ff ffaa 	bl	a4 <compute_taylor_cosine>
 150:	4621      	mov	r1, r4
 152:	a805      	add	r0, sp, #20
 154:	f7ff ff82 	bl	5c <compute_taylor_sine>
 158:	9b02      	ldr	r3, [sp, #8]
 15a:	9a0a      	ldr	r2, [sp, #40]	@ 0x28
 15c:	990b      	ldr	r1, [sp, #44]	@ 0x2c
 15e:	8013      	strh	r3, [r2, #0]
 160:	e9dd 3203 	ldrd	r3, r2, [sp, #12]
 164:	800b      	strh	r3, [r1, #0]
 166:	990c      	ldr	r1, [sp, #48]	@ 0x30
 168:	9b05      	ldr	r3, [sp, #20]
 16a:	800a      	strh	r2, [r1, #0]
 16c:	9a0d      	ldr	r2, [sp, #52]	@ 0x34
 16e:	8013      	strh	r3, [r2, #0]
 170:	b006      	add	sp, #24
 172:	bd70      	pop	{r4, r5, r6, pc}
 174:	4611      	mov	r1, r2
 176:	466a      	mov	r2, sp
 178:	f7ff ff42 	bl	0 <compute_pla_arctan>
 17c:	9c00      	ldr	r4, [sp, #0]
 17e:	e7c5      	b.n	10c <compute_rotation_factors+0x34>
 180:	4631      	mov	r1, r6
 182:	4628      	mov	r0, r5
 184:	aa01      	add	r2, sp, #4
 186:	f7ff ff3b 	bl	0 <compute_pla_arctan>
 18a:	9b01      	ldr	r3, [sp, #4]
 18c:	e7d0      	b.n	130 <compute_rotation_factors+0x58>
 18e:	bf00      	nop
