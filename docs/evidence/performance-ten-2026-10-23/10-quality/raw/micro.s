	.build_version macos, 11, 0
	.section	__TEXT,__text,regular,pure_instructions
	.p2align	2
__RINvNtCs3bJEMBXHbwl_4core3ptr9drop_glueINtNtCs8Hh7wWMBHrQ_5alloc3vec3VecNtNtBG_6string6StringEECs4ke2dbba7n7_5micro:
	.cfi_startproc
	stp	x22, x21, [sp, #-48]!
	.cfi_def_cfa_offset 48
	stp	x20, x19, [sp, #16]
	stp	x29, x30, [sp, #32]
	add	x29, sp, #32
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	.cfi_offset w19, -24
	.cfi_offset w20, -32
	.cfi_offset w21, -40
	.cfi_offset w22, -48
	.cfi_remember_state
	mov	x20, x0
	ldp	x19, x21, [x0, #8]
	cbz	x21, LBB0_5
	add	x22, x19, #8
	b	LBB0_3
LBB0_2:
	add	x22, x22, #24
	subs	x21, x21, #1
	b.eq	LBB0_5
LBB0_3:
	ldur	x1, [x22, #-8]
	cbz	x1, LBB0_2
	ldr	x0, [x22]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB0_2
LBB0_5:
	ldr	x8, [x20]
	cbz	x8, LBB0_7
	add	x8, x8, x8, lsl #1
	lsl	x1, x8, #3
	mov	x0, x19
	mov	w2, #8
	.cfi_def_cfa wsp, 48
	ldp	x29, x30, [sp, #32]
	ldp	x20, x19, [sp, #16]
	ldp	x22, x21, [sp], #48
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	.cfi_restore w19
	.cfi_restore w20
	.cfi_restore w21
	.cfi_restore w22
	b	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB0_7:
	.cfi_restore_state
	.cfi_def_cfa wsp, 48
	ldp	x29, x30, [sp, #32]
	ldp	x20, x19, [sp, #16]
	ldp	x22, x21, [sp], #48
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	.cfi_restore w19
	.cfi_restore w20
	.cfi_restore w21
	.cfi_restore w22
	ret
	.cfi_endproc

	.p2align	2
__RINvNtCs3bJEMBXHbwl_4core3ptr9drop_glueNtNtCs8Hh7wWMBHrQ_5alloc6string6StringECs4ke2dbba7n7_5micro:
	.cfi_startproc
	ldr	x1, [x0]
	cbz	x1, LBB1_2
	ldr	x0, [x0, #8]
	mov	w2, #1
	b	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB1_2:
	ret
	.cfi_endproc

	.p2align	2
__RINvNtCs3bJEMBXHbwl_4core3ptr9drop_glueNtNtCsdnanKjkF2cC_3std3env4ArgsECs4ke2dbba7n7_5micro:
	.cfi_startproc
	stp	x22, x21, [sp, #-48]!
	.cfi_def_cfa_offset 48
	stp	x20, x19, [sp, #16]
	stp	x29, x30, [sp, #32]
	add	x29, sp, #32
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	.cfi_offset w19, -24
	.cfi_offset w20, -32
	.cfi_offset w21, -40
	.cfi_offset w22, -48
	.cfi_remember_state
	mov	x19, x0
	ldr	x8, [x0, #8]
	ldr	x9, [x0, #24]
	subs	x9, x9, x8
	b.eq	LBB2_5
	mov	x10, #-6148914691236517206
	movk	x10, #43691
	umulh	x9, x9, x10
	lsr	x20, x9, #4
	add	x21, x8, #8
	b	LBB2_3
LBB2_2:
	add	x21, x21, #24
	subs	x20, x20, #1
	b.eq	LBB2_5
LBB2_3:
	ldur	x1, [x21, #-8]
	cbz	x1, LBB2_2
	ldr	x0, [x21]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB2_2
LBB2_5:
	ldr	x8, [x19, #16]
	cbz	x8, LBB2_7
	ldr	x0, [x19]
	add	x8, x8, x8, lsl #1
	lsl	x1, x8, #3
	mov	w2, #8
	.cfi_def_cfa wsp, 48
	ldp	x29, x30, [sp, #32]
	ldp	x20, x19, [sp, #16]
	ldp	x22, x21, [sp], #48
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	.cfi_restore w19
	.cfi_restore w20
	.cfi_restore w21
	.cfi_restore w22
	b	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB2_7:
	.cfi_restore_state
	.cfi_def_cfa wsp, 48
	ldp	x29, x30, [sp, #32]
	ldp	x20, x19, [sp, #16]
	ldp	x22, x21, [sp], #48
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	.cfi_restore w19
	.cfi_restore w20
	.cfi_restore w21
	.cfi_restore w22
	ret
	.cfi_endproc

	.p2align	2
__RINvNtCs3bJEMBXHbwl_4core9panicking13assert_failedINtNtB4_6result6ResultINtNtCs8Hh7wWMBHrQ_5alloc3vec3VechENtNtB1d_6string6StringEBM_ECs4ke2dbba7n7_5micro:
	.cfi_startproc
	sub	sp, sp, #32
	stp	x29, x30, [sp, #16]
	add	x29, sp, #16
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	mov	x7, x4
	mov	x6, x3
	mov	x5, x2
	stp	x0, x1, [sp]
Lloh0:
	adrp	x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.1@PAGE
Lloh1:
	add	x2, x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.1@PAGEOFF
	mov	x1, sp
	add	x3, sp, #8
	mov	w0, #0
	mov	x4, x2
	bl	__RNvNtCs3bJEMBXHbwl_4core9panicking19assert_failed_inner
	.loh AdrpAdd	Lloh0, Lloh1
	.cfi_endproc

	.private_extern	__RINvNtCsdnanKjkF2cC_3std2rt10lang_startuECs4ke2dbba7n7_5micro
	.globl	__RINvNtCsdnanKjkF2cC_3std2rt10lang_startuECs4ke2dbba7n7_5micro
	.p2align	2
__RINvNtCsdnanKjkF2cC_3std2rt10lang_startuECs4ke2dbba7n7_5micro:
	.cfi_startproc
	sub	sp, sp, #32
	.cfi_def_cfa_offset 32
	stp	x29, x30, [sp, #16]
	add	x29, sp, #16
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	mov	x4, x3
	mov	x3, x2
	mov	x2, x1
	str	x0, [sp, #8]
Lloh2:
	adrp	x1, l_anon.b8f6fedf4e81f24af0c924d0260478db.2@PAGE
Lloh3:
	add	x1, x1, l_anon.b8f6fedf4e81f24af0c924d0260478db.2@PAGEOFF
	add	x0, sp, #8
	bl	__RNvNtCsdnanKjkF2cC_3std2rt19lang_start_internal
	.cfi_def_cfa wsp, 32
	ldp	x29, x30, [sp, #16]
	add	sp, sp, #32
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	ret
	.loh AdrpAdd	Lloh2, Lloh3
	.cfi_endproc

	.p2align	2
__RINvNtNtCsdnanKjkF2cC_3std3sys9backtrace28___rust_begin_short_backtraceFEuuECs4ke2dbba7n7_5micro:
	.cfi_startproc
	stp	x29, x30, [sp, #-16]!
	.cfi_def_cfa_offset 16
	mov	x29, sp
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	blr	x0
	; InlineAsm Start
	; InlineAsm End
	.cfi_def_cfa wsp, 16
	ldp	x29, x30, [sp], #16
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	ret
	.cfi_endproc

	.p2align	2
__RINvNvMs2_NtCs8Hh7wWMBHrQ_5alloc7raw_vecINtB8_11RawVecInnerpE7reserve21do_reserve_and_handleNtNtBa_5alloc6GlobalECs4ke2dbba7n7_5micro:
	.cfi_startproc
	sub	sp, sp, #64
	.cfi_def_cfa_offset 64
	stp	x20, x19, [sp, #32]
	stp	x29, x30, [sp, #48]
	add	x29, sp, #48
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	.cfi_offset w19, -24
	.cfi_offset w20, -32
	.cfi_remember_state
	adds	x8, x2, x1
	b.hs	LBB6_3
	mov	x5, x4
	mov	x4, x3
	mov	x19, x0
	ldp	x1, x2, [x0]
	lsl	x9, x1, #1
	cmp	x8, x9
	csel	x8, x8, x9, hi
	mov	w9, #4
	mov	w10, #8
	cmp	x5, #1
	csel	x9, x10, x9, eq
	cmp	x8, x9
	csel	x20, x8, x9, hi
	add	x0, sp, #8
	mov	x3, x20
	bl	__RNvMs5_NtCs8Hh7wWMBHrQ_5alloc7raw_vecNtB5_11RawVecInner11finish_growCs4ke2dbba7n7_5micro
	ldr	x8, [sp, #8]
	cbnz	x8, LBB6_4
	ldr	x8, [sp, #16]
	stp	x20, x8, [x19]
	.cfi_def_cfa wsp, 64
	ldp	x29, x30, [sp, #48]
	ldp	x20, x19, [sp, #32]
	add	sp, sp, #64
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	.cfi_restore w19
	.cfi_restore w20
	ret
LBB6_3:
	.cfi_restore_state
	mov	x0, #0
	bl	__RNvNtCs8Hh7wWMBHrQ_5alloc7raw_vec12handle_error
LBB6_4:
	ldp	x0, x1, [sp, #16]
	bl	__RNvNtCs8Hh7wWMBHrQ_5alloc7raw_vec12handle_error
	.cfi_endproc

	.p2align	2
__RNCINvNtCsdnanKjkF2cC_3std2rt10lang_startuE0Cs4ke2dbba7n7_5micro:
	.cfi_startproc
	stp	x29, x30, [sp, #-16]!
	.cfi_def_cfa_offset 16
	mov	x29, sp
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	ldr	x0, [x0]
	bl	__RINvNtNtCsdnanKjkF2cC_3std3sys9backtrace28___rust_begin_short_backtraceFEuuECs4ke2dbba7n7_5micro
	mov	w0, #0
	.cfi_def_cfa wsp, 16
	ldp	x29, x30, [sp], #16
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	ret
	.cfi_endproc

	.p2align	2
__RNSNvYNCINvNtCsdnanKjkF2cC_3std2rt10lang_startuE0INtNtNtCs3bJEMBXHbwl_4core3ops8function6FnOnceuE9call_once6vtableCs4ke2dbba7n7_5micro:
	.cfi_startproc
	stp	x29, x30, [sp, #-16]!
	.cfi_def_cfa_offset 16
	mov	x29, sp
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	ldr	x0, [x0]
	bl	__RINvNtNtCsdnanKjkF2cC_3std3sys9backtrace28___rust_begin_short_backtraceFEuuECs4ke2dbba7n7_5micro
	mov	w0, #0
	.cfi_def_cfa wsp, 16
	ldp	x29, x30, [sp], #16
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	ret
	.cfi_endproc

	.section	__TEXT,__literal16,16byte_literals
	.p2align	4, 0x0
lCPI9_0:
	.byte	4
	.byte	255
	.byte	255
	.byte	255
	.byte	5
	.byte	255
	.byte	255
	.byte	255
	.byte	6
	.byte	255
	.byte	255
	.byte	255
	.byte	7
	.byte	255
	.byte	255
	.byte	255
lCPI9_1:
	.byte	0
	.byte	255
	.byte	255
	.byte	255
	.byte	1
	.byte	255
	.byte	255
	.byte	255
	.byte	2
	.byte	255
	.byte	255
	.byte	255
	.byte	3
	.byte	255
	.byte	255
	.byte	255
lCPI9_2:
	.byte	8
	.byte	255
	.byte	255
	.byte	255
	.byte	9
	.byte	255
	.byte	255
	.byte	255
	.byte	10
	.byte	255
	.byte	255
	.byte	255
	.byte	11
	.byte	255
	.byte	255
	.byte	255
lCPI9_3:
	.byte	12
	.byte	255
	.byte	255
	.byte	255
	.byte	13
	.byte	255
	.byte	255
	.byte	255
	.byte	14
	.byte	255
	.byte	255
	.byte	255
	.byte	15
	.byte	255
	.byte	255
	.byte	255
lCPI9_4:
	.quad	0
	.quad	15
lCPI9_5:
	.quad	0
	.quad	1
lCPI9_6:
	.quad	2
	.quad	3
lCPI9_7:
	.quad	26
	.quad	27
lCPI9_8:
	.quad	31
	.quad	62
lCPI9_9:
	.quad	63
	.quad	64
lCPI9_10:
	.quad	65
	.quad	127
lCPI9_11:
	.quad	150
	.quad	300
lCPI9_12:
	.quad	1
	.quad	0
lCPI9_13:
	.quad	2
	.quad	127
lCPI9_14:
	.quad	-1
	.quad	0
	.section	__TEXT,__text,regular,pure_instructions
	.private_extern	__RNvCs4ke2dbba7n7_5micro4main
	.globl	__RNvCs4ke2dbba7n7_5micro4main
	.p2align	2
__RNvCs4ke2dbba7n7_5micro4main:
Lfunc_begin0:
	.cfi_startproc
	.cfi_personality 155, _rust_eh_personality
	.cfi_lsda 16, Lexception0
	stp	d11, d10, [sp, #-128]!
	.cfi_def_cfa_offset 128
	stp	d9, d8, [sp, #16]
	stp	x28, x27, [sp, #32]
	stp	x26, x25, [sp, #48]
	stp	x24, x23, [sp, #64]
	stp	x22, x21, [sp, #80]
	stp	x20, x19, [sp, #96]
	stp	x29, x30, [sp, #112]
	add	x29, sp, #112
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	.cfi_offset w19, -24
	.cfi_offset w20, -32
	.cfi_offset w21, -40
	.cfi_offset w22, -48
	.cfi_offset w23, -56
	.cfi_offset w24, -64
	.cfi_offset w25, -72
	.cfi_offset w26, -80
	.cfi_offset w27, -88
	.cfi_offset w28, -96
	.cfi_offset b8, -104
	.cfi_offset b9, -112
	.cfi_offset b10, -120
	.cfi_offset b11, -128
	.cfi_remember_state
	sub	sp, sp, #608
	add	x8, sp, #400
	bl	__RNvNtCsdnanKjkF2cC_3std3env4args
Ltmp0:
	add	x8, sp, #240
	add	x0, sp, #400
	bl	__RNvXsc_NtCsdnanKjkF2cC_3std3envNtB5_4ArgsNtNtNtNtCs3bJEMBXHbwl_4core4iter6traits8iterator8Iterator4next
Ltmp1:
	ldr	x19, [sp, #240]
	cmn	x19, #1
	b.eq	LBB9_276
	ldr	x21, [sp, #248]
	ldr	x8, [sp, #408]
	ldr	x9, [sp, #424]
	mov	x10, #9223372036854775776
	sub	x9, x9, x8
	lsr	x8, x9, #3
	mov	x11, #-6148914691236517206
	movk	x11, #43691
	mul	x8, x8, x11
	mov	w11, #3
	cmp	x8, #3
	csel	x8, x8, x11, hi
	cmp	x9, x10
	b.ls	LBB9_5
	mov	x23, #0
LBB9_4:
Ltmp86:
	mov	x0, x23
	mov	x1, x22
	bl	__RNvNtCs8Hh7wWMBHrQ_5alloc7raw_vec12handle_error
Ltmp87:
	b	LBB9_293
LBB9_5:
	ldr	x25, [sp, #256]
	add	x26, x8, #1
	add	x8, x26, x26, lsl #1
	lsl	x22, x8, #3
	cbz	x22, LBB9_8
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	w23, #8
	mov	x0, x22
	mov	w1, #8
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	cbz	x0, LBB9_4
	mov	x20, x0
	b	LBB9_9
LBB9_8:
	mov	x26, #0
	mov	w20, #8
LBB9_9:
	mov	x24, #0
	add	x28, sp, #400
	stp	x19, x21, [x20]
	str	x25, [x20, #16]
	stp	x26, x20, [x29, #-160]
	mov	w8, #1
	stur	x8, [x29, #-144]
	ldp	q0, q1, [x28]
	stp	q0, q1, [sp, #240]
	mov	w23, #2
	mov	x25, #-6148914691236517206
	movk	x25, #43691
	mov	x26, #1
	b	LBB9_12
LBB9_10:
	ldur	x20, [x29, #-152]
LBB9_11:
	add	x8, x20, x24
	stp	x21, x22, [x8, #24]
	str	x27, [x8, #40]
	stur	x23, [x29, #-144]
	add	x23, x23, #1
	add	x24, x24, #24
LBB9_12:
Ltmp3:
	sub	x8, x29, #208
	add	x0, sp, #240
	bl	__RNvXsc_NtCsdnanKjkF2cC_3std3envNtB5_4ArgsNtNtNtNtCs3bJEMBXHbwl_4core4iter6traits8iterator8Iterator4next
Ltmp4:
	sub	x19, x23, #1
	ldur	x21, [x29, #-208]
	cmn	x21, #1
	b.eq	LBB9_16
	ldp	x22, x27, [x29, #-200]
	ldur	x8, [x29, #-160]
	cmp	x19, x8
	b.ne	LBB9_11
	ldr	x8, [sp, #264]
	ldr	x9, [sp, #248]
	sub	x8, x8, x9
	lsr	x8, x8, #3
	madd	x2, x8, x25, x26
Ltmp6:
	sub	x0, x29, #160
	sub	x1, x23, #1
	mov	w3, #8
	mov	w4, #24
	bl	__RINvNvMs2_NtCs8Hh7wWMBHrQ_5alloc7raw_vecINtB8_11RawVecInnerpE7reserve21do_reserve_and_handleNtNtBa_5alloc6GlobalECs4ke2dbba7n7_5micro
Ltmp7:
	b	LBB9_10
LBB9_16:
	ldr	x8, [sp, #248]
	ldr	x9, [sp, #264]
	subs	x9, x9, x8
	b.eq	LBB9_21
	mov	x10, #-6148914691236517206
	movk	x10, #43691
	umulh	x9, x9, x10
	lsr	x20, x9, #4
	add	x21, x8, #8
	b	LBB9_19
LBB9_18:
	add	x21, x21, #24
	subs	x20, x20, #1
	b.eq	LBB9_21
LBB9_19:
	ldur	x1, [x21, #-8]
	cbz	x1, LBB9_18
	ldr	x0, [x21]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB9_18
LBB9_21:
	ldr	x8, [sp, #256]
	cbz	x8, LBB9_23
	ldr	x0, [sp, #240]
	add	x8, x8, x8, lsl #1
	lsl	x1, x8, #3
	mov	w2, #8
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_23:
	ldp	x8, x20, [x29, #-160]
	stp	x8, x20, [sp, #136]
	cmp	x19, #2
	b.lo	LBB9_280
	ldr	x8, [x20, #40]
	cmp	x8, #6
	b.ne	LBB9_26
	ldr	x8, [x20, #32]
	ldr	w9, [x8]
	ldrh	w8, [x8, #4]
	mov	w10, #25974
	movk	w10, #26994, lsl #16
	cmp	w9, w10
	mov	w9, #31078
	ccmp	w8, w9, #0, eq
	b.eq	LBB9_44
LBB9_26:
	cmp	x23, #3
	b.eq	LBB9_285
	ldp	x8, x9, [x20, #56]
	cmp	x9, #7
	b.gt	LBB9_34
	cmp	x9, #4
	b.le	LBB9_41
	cmp	x9, #5
	b.eq	LBB9_134
	cmp	x9, #7
	b.ne	LBB9_263
	ldr	w9, [x8]
	ldur	w10, [x8, #3]
	mov	w11, #27760
	movk	w11, #29793, lsl #16
	cmp	w9, w11
	mov	w9, #25972
	movk	w9, #30049, lsl #16
	ccmp	w10, w9, #0, eq
	b.eq	LBB9_147
	ldr	w9, [x8]
	ldur	w8, [x8, #3]
	mov	w10, #28265
	movk	w10, #24950, lsl #16
	cmp	w9, w10
	mov	w9, #27745
	movk	w9, #25705, lsl #16
	ccmp	w8, w9, #0, eq
	b.ne	LBB9_263
	str	wzr, [sp, #192]
	mov	w27, #4
	mov	w25, #1
	b	LBB9_149
LBB9_34:
	cmp	x9, #8
	b.eq	LBB9_136
	cmp	x9, #10
	b.eq	LBB9_138
	cmp	x9, #9
	b.ne	LBB9_263
	ldr	x9, [x8]
	ldrb	w10, [x8, #8]
	cmp	w10, #48
	mov	x10, #24946
	movk	x10, #25710, lsl #16
	movk	x10, #28015, lsl #32
	movk	x10, #13617, lsl #48
	ccmp	x9, x10, #0, eq
	b.eq	LBB9_148
	ldr	x9, [x8]
	ldrb	w10, [x8, #8]
	cmp	w10, #48
	mov	x10, #24946
	movk	x10, #25710, lsl #16
	movk	x10, #28015, lsl #32
	movk	x10, #12339, lsl #48
	ccmp	x9, x10, #0, eq
	b.eq	LBB9_237
	ldr	x9, [x8]
	ldrb	w8, [x8, #8]
	cmp	w8, #103
	mov	x8, #29537
	movk	x8, #25955, lsl #16
	movk	x8, #25710, lsl #32
	movk	x8, #28265, lsl #48
	ccmp	x9, x8, #0, eq
	b.ne	LBB9_263
	mov	w25, #0
	str	wzr, [sp, #192]
	mov	w27, #2
	b	LBB9_149
LBB9_41:
	b.ne	LBB9_140
	ldr	w8, [x8]
	mov	w9, #28524
	movk	w9, #26478, lsl #16
	cmp	w8, w9
	b.ne	LBB9_263
	mov	w25, #0
	str	wzr, [sp, #192]
	mov	w27, #0
	mov	w8, #63
	str	x8, [sp, #176]
	mov	w8, #10000
	b	LBB9_151
LBB9_44:
	str	xzr, [sp, #208]
	mov	x10, #0
Lloh4:
	adrp	x8, lCPI9_4@PAGE
Lloh5:
	ldr	q0, [x8, lCPI9_4@PAGEOFF]
Lloh6:
	adrp	x8, lCPI9_5@PAGE
Lloh7:
	ldr	q1, [x8, lCPI9_5@PAGEOFF]
	add	x8, sp, #240
	add	x11, x8, #16
	stp	q0, q1, [sp, #240]
Lloh8:
	adrp	x8, lCPI9_6@PAGE
Lloh9:
	ldr	q0, [x8, lCPI9_6@PAGEOFF]
Lloh10:
	adrp	x8, lCPI9_7@PAGE
Lloh11:
	ldr	q1, [x8, lCPI9_7@PAGEOFF]
	stp	q0, q1, [sp, #272]
Lloh12:
	adrp	x8, lCPI9_8@PAGE
Lloh13:
	ldr	q0, [x8, lCPI9_8@PAGEOFF]
Lloh14:
	adrp	x8, lCPI9_9@PAGE
Lloh15:
	ldr	q1, [x8, lCPI9_9@PAGEOFF]
	stp	q0, q1, [sp, #304]
Lloh16:
	adrp	x8, lCPI9_10@PAGE
Lloh17:
	ldr	q0, [x8, lCPI9_10@PAGEOFF]
	mov	w8, #10000
Lloh18:
	adrp	x9, lCPI9_11@PAGE
Lloh19:
	ldr	q1, [x9, lCPI9_11@PAGEOFF]
	add	x9, sp, #400
	add	x9, x9, #24
	str	x9, [sp, #160]
	mov	w9, #7323
	movk	w9, #1, lsl #16
	mov	w23, #65
	stp	q0, q1, [sp, #336]
	str	x8, [sp, #368]
Lloh20:
	adrp	x25, l_anon.b8f6fedf4e81f24af0c924d0260478db.12@PAGE
Lloh21:
	add	x25, x25, l_anon.b8f6fedf4e81f24af0c924d0260478db.12@PAGEOFF
Lloh22:
	adrp	x8, lCPI9_12@PAGE
Lloh23:
	ldr	q0, [x8, lCPI9_12@PAGEOFF]
	str	q0, [sp, #112]
	mov	x26, #18725
	movk	x26, #9362, lsl #16
	movk	x26, #37449, lsl #32
	movk	x26, #18724, lsl #48
Lloh24:
	adrp	x8, lCPI9_13@PAGE
Lloh25:
	ldr	q0, [x8, lCPI9_13@PAGEOFF]
	str	q0, [sp, #96]
Lloh26:
	adrp	x8, lCPI9_14@PAGE
Lloh27:
	ldr	q0, [x8, lCPI9_14@PAGEOFF]
	str	q0, [sp, #80]
	str	xzr, [sp, #232]
LBB9_45:
	ldr	x21, [x11, x10, lsl #3]
	str	x21, [sp, #384]
	str	wzr, [sp, #396]
	tbnz	x21, #63, LBB9_143
	mov	w8, #1
	str	x8, [sp, #72]
	stp	x11, x9, [sp, #8]
	add	x10, x10, #1
	str	x10, [sp, #32]
	cbz	x21, LBB9_51
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	w24, #1
	mov	x0, x21
	mov	w1, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	cbz	x0, LBB9_144
	mov	x22, x0
	mov	x8, #0
	mov	w9, #1
	str	w9, [sp, #44]
	strb	w23, [x0, x8]
	cmp	x24, x21
	b.ne	LBB9_63
LBB9_49:
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	x0, x21
	mov	w1, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	str	x0, [sp, #192]
	cbz	x0, LBB9_289
	mov	x8, #0
	mov	w23, #0
	mov	w9, #73
	mov	w20, #1
	b	LBB9_67
LBB9_51:
	mov	w23, #1
	mov	x9, x23
	mov	w22, #1
	mov	w8, #1
	str	x8, [sp, #192]
	b	LBB9_73
LBB9_52:
	mov	x8, x24
	add	x24, x24, #1
	add	x9, x25, x8
	b	LBB9_55
LBB9_53:
	add	x10, x22, x24
	sturb	w12, [x10, #-1]
	cmp	x21, x24
	b.eq	LBB9_65
LBB9_54:
	add	x24, x24, #1
	add	x9, x9, #1
	add	x8, x8, #1
LBB9_55:
	cmp	w23, #1
	b.eq	LBB9_53
	cmp	w23, #2
	b.ne	LBB9_58
	lsr	x10, x8, #1
	umulh	x10, x10, x26
	lsr	x10, x10, #1
	lsl	x11, x10, #1
	sub	x10, x11, x10, lsl #4
	ldrb	w10, [x9, x10]
	add	x11, x22, x24
	sturb	w10, [x11, #-1]
	cmp	x21, x24
	b.ne	LBB9_54
	b	LBB9_68
LBB9_58:
	cbz	w23, LBB9_62
	ldr	x8, [sp, #16]
	eor	x8, x8, x8, lsl #13
	eor	x8, x8, x8, lsr #7
	eor	x9, x8, x8, lsl #17
	lsr	x8, x9, #1
	umulh	x8, x8, x26
	lsr	x8, x8, #1
	str	x9, [sp, #16]
	mov	w10, #14
	msub	x8, x8, x10, x9
	ldrb	w8, [x25, x8]
	add	x9, x22, x24
	sturb	w8, [x9, #-1]
	cmp	x21, x24
	b.ne	LBB9_52
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	x0, x21
	mov	w1, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	str	x0, [sp, #192]
	cbz	x0, LBB9_289
	mov	x8, #0
	ldr	w12, [sp, #44]
	b	LBB9_120
LBB9_62:
	sub	x8, x24, #1
	mov	w23, #65
	strb	w23, [x22, x8]
	cmp	x24, x21
	b.eq	LBB9_49
LBB9_63:
	mov	w23, #0
LBB9_64:
	mov	w12, #78
	b	LBB9_52
LBB9_65:
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	w20, #1
	mov	x0, x21
	mov	w1, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	str	x0, [sp, #192]
	cbz	x0, LBB9_289
	mov	x8, #0
	mov	w9, #0
	mov	x23, x20
LBB9_67:
	ldr	w12, [sp, #44]
	b	LBB9_71
LBB9_68:
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	x0, x21
	mov	w1, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	str	x0, [sp, #192]
	cbz	x0, LBB9_289
	mov	x8, #0
	mov	w20, #1
	ldr	w12, [sp, #44]
LBB9_70:
	mov	w23, #2
	mov	x9, x8
LBB9_71:
	ldr	x10, [sp, #192]
	strb	w9, [x10, x8]
	cmp	x20, x21
	b.ne	LBB9_119
	mov	w9, #0
	mov	x23, x12
	ldr	x20, [sp, #144]
LBB9_73:
	str	x9, [sp, #24]
	str	w23, [sp, #44]
LBB9_74:
	str	xzr, [sp, #176]
	str	xzr, [sp, #48]
	str	wzr, [sp, #152]
	mov	w9, #0
	mov	x25, #0
	mov	x10, #0
	ldp	q0, q1, [sp, #96]
	stp	q1, q0, [x28]
	ldr	q0, [sp, #80]
	str	q0, [x28, #32]
	mov	w8, #65
	str	x8, [sp, #448]
	strb	wzr, [sp, #456]
	cmp	w9, #2
	b.eq	LBB9_78
LBB9_75:
	cmp	x25, #65
	b.ls	LBB9_77
	mov	w8, #2
	str	w8, [sp, #152]
	b	LBB9_78
LBB9_77:
	str	x10, [sp, #64]
	str	wzr, [sp, #152]
	str	wzr, [sp, #60]
	add	x8, x25, #1
	str	x8, [sp, #48]
	add	x20, x25, #1
	b	LBB9_80
LBB9_78:
	cmp	x10, #2
	b.eq	LBB9_114
	add	x9, x10, #1
	mov	x20, x25
	ldr	x8, [sp, #160]
	ldr	x25, [x8, x10, lsl #3]
	mov	w8, #2
	str	w8, [sp, #60]
	str	x9, [sp, #176]
	str	x9, [sp, #64]
LBB9_80:
	mov	x24, x26
	stur	x25, [x29, #-248]
Ltmp41:
	sub	x8, x29, #240
	mov	x0, x22
	mov	x1, x21
	mov	x2, #0
	mov	x4, x25
	bl	__RNvCs4ke2dbba7n7_5micro8baseline
Ltmp42:
Ltmp43:
	sub	x8, x29, #160
	mov	x0, x22
	mov	x1, x21
	mov	x2, #0
	mov	x4, x25
	bl	__RNvCs4ke2dbba7n7_5micro9candidate
Ltmp44:
	ldur	x28, [x29, #-240]
	ldur	x8, [x29, #-160]
	cmp	x28, x8
	b.ne	LBB9_241
	ldur	x2, [x29, #-216]
	ldur	x8, [x29, #-136]
	cmp	x2, x8
	b.ne	LBB9_241
	ldur	x27, [x29, #-144]
	ldur	x26, [x29, #-224]
	mov	x0, x26
	mov	x1, x27
	bl	_memcmp
	cbnz	w0, LBB9_241
	ldur	x1, [x29, #-152]
	cbz	x1, LBB9_87
	mov	x0, x27
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_87:
	ldur	x1, [x29, #-232]
	cbz	x1, LBB9_89
	mov	x0, x26
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_89:
	ldr	x8, [sp, #208]
	add	x8, x8, #1
	str	x8, [sp, #232]
Ltmp45:
	sub	x8, x29, #240
	mov	x0, x22
	mov	x1, x21
	ldr	x2, [sp, #192]
	mov	x3, x21
	mov	x4, x25
	bl	__RNvCs4ke2dbba7n7_5micro8baseline
Ltmp46:
Ltmp48:
	sub	x8, x29, #160
	mov	x0, x22
	mov	x1, x21
	ldr	x2, [sp, #192]
	mov	x3, x21
	mov	x4, x25
	bl	__RNvCs4ke2dbba7n7_5micro9candidate
Ltmp49:
	ldur	x28, [x29, #-240]
	ldur	x8, [x29, #-160]
	cmp	x28, x8
	b.ne	LBB9_241
	ldur	x2, [x29, #-216]
	ldur	x8, [x29, #-136]
	cmp	x2, x8
	b.ne	LBB9_241
	ldur	x27, [x29, #-144]
	ldur	x26, [x29, #-224]
	mov	x0, x26
	mov	x1, x27
	bl	_memcmp
	cbnz	w0, LBB9_241
	ldur	x1, [x29, #-152]
	cbz	x1, LBB9_96
	mov	x0, x27
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_96:
	ldur	x1, [x29, #-232]
	cbz	x1, LBB9_98
	mov	x0, x26
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_98:
	ldr	x8, [sp, #208]
	add	x8, x8, #2
	str	x8, [sp, #232]
	add	x8, x21, #1
	tbnz	x8, #63, LBB9_145
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	add	x0, x21, #1
	mov	w1, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	cbz	x0, LBB9_146
	mov	x26, x0
	add	x2, x21, #1
	mov	w1, #33
	bl	_memset
Ltmp54:
	sub	x8, x29, #160
	add	x3, x21, #1
	mov	x0, x22
	mov	x1, x21
	mov	x2, x26
	mov	x4, x25
	bl	__RNvCs4ke2dbba7n7_5micro8baseline
Ltmp55:
Ltmp57:
	sub	x8, x29, #208
	add	x3, x21, #1
	mov	x0, x22
	mov	x1, x21
	mov	x2, x26
	mov	x4, x25
	bl	__RNvCs4ke2dbba7n7_5micro9candidate
Ltmp58:
	ldur	x28, [x29, #-160]
	ldur	x8, [x29, #-208]
	cmp	x28, x8
	b.ne	LBB9_264
	ldur	x2, [x29, #-136]
	ldur	x8, [x29, #-184]
	cmp	x2, x8
	b.ne	LBB9_264
	ldur	x27, [x29, #-192]
	ldur	x25, [x29, #-144]
	mov	x0, x25
	mov	x1, x27
	bl	_memcmp
	cbnz	w0, LBB9_264
	ldur	x1, [x29, #-200]
	cbz	x28, LBB9_111
	cbz	x1, LBB9_108
	mov	x0, x27
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_108:
	add	x28, sp, #400
	ldur	x1, [x29, #-152]
	cbz	x1, LBB9_110
LBB9_109:
	mov	x0, x25
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_110:
	ldr	x8, [sp, #208]
	add	x8, x8, #3
	str	x8, [sp, #208]
	str	x8, [sp, #232]
	add	x1, x21, #1
	mov	x0, x26
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	mov	x25, x20
	ldr	x20, [sp, #144]
	mov	x26, x24
	ldr	x10, [sp, #64]
	ldr	w9, [sp, #60]
	cmp	w9, #2
	b.ne	LBB9_75
	b	LBB9_78
LBB9_111:
	cbz	x1, LBB9_113
	mov	x0, x27
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_113:
	ldur	x1, [x29, #-152]
	add	x28, sp, #400
	cbnz	x1, LBB9_109
	b	LBB9_110
LBB9_114:
	ldr	x8, [sp, #24]
	tbnz	w8, #0, LBB9_116
	ldr	x0, [sp, #192]
	mov	x1, x21
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	mov	x0, x22
	mov	x1, x21
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_116:
	ldr	w8, [sp, #44]
	cmp	w8, #8
	b.eq	LBB9_132
	str	w8, [sp, #396]
	add	w8, w8, #1
	str	w8, [sp, #44]
	mov	w8, #1
	str	x8, [sp, #24]
	mov	w22, #1
	mov	w8, #1
	str	x8, [sp, #192]
	cbz	x21, LBB9_74
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	x0, x21
	mov	w1, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	mov	x22, x0
	mov	x24, #0
Lloh28:
	adrp	x25, l_anon.b8f6fedf4e81f24af0c924d0260478db.12@PAGE
Lloh29:
	add	x25, x25, l_anon.b8f6fedf4e81f24af0c924d0260478db.12@PAGEOFF
	cbnz	x0, LBB9_64
	b	LBB9_290
LBB9_119:
	mov	x8, x20
LBB9_120:
	add	x20, x8, #1
	cmp	w23, #2
	b.gt	LBB9_124
	mov	w9, #73
	cbz	w23, LBB9_71
	cmp	w23, #1
	b.eq	LBB9_128
	cmp	w23, #2
	b.eq	LBB9_70
	b	LBB9_131
LBB9_124:
	cmp	w23, #3
	b.eq	LBB9_129
	cmp	w23, #4
	b.eq	LBB9_130
	cmp	w23, #5
	b.ne	LBB9_131
	mov	x9, #44049
	movk	x9, #52643, lsl #16
	movk	x9, #5371, lsl #32
	movk	x9, #3223, lsl #48
	umulh	x9, x8, x9
	sub	w10, w8, w9
	add	w9, w9, w10, lsr #1
	lsr	w9, w9, #5
	neg	w10, w8
	mov	w11, #61
	madd	w9, w9, w11, w10
	add	w9, w9, #93
	mov	w23, #5
	b	LBB9_71
LBB9_128:
	mov	w9, #0
	b	LBB9_71
LBB9_129:
	mov	w9, #255
	b	LBB9_71
LBB9_130:
	mov	x9, #44049
	movk	x9, #52643, lsl #16
	movk	x9, #5371, lsl #32
	movk	x9, #3223, lsl #48
	umulh	x9, x8, x9
	sub	w10, w8, w9
	add	w9, w9, w10, lsr #1
	lsr	w9, w9, #5
	mov	w10, #61
	msub	w9, w9, w10, w8
	add	w9, w9, #33
	mov	w23, #4
	b	LBB9_71
LBB9_131:
	ldr	x9, [sp, #16]
	eor	x9, x9, x9, lsl #13
	eor	x9, x9, x9, lsr #7
	eor	x10, x9, x9, lsl #17
	str	x10, [sp, #16]
	b	LBB9_71
LBB9_132:
	ldr	x10, [sp, #32]
	cmp	x10, #15
Lloh30:
	adrp	x25, l_anon.b8f6fedf4e81f24af0c924d0260478db.12@PAGE
Lloh31:
	add	x25, x25, l_anon.b8f6fedf4e81f24af0c924d0260478db.12@PAGEOFF
	ldp	x11, x9, [sp, #8]
	mov	w23, #65
	b.ne	LBB9_45
	mov	w20, #0
	mov	w24, #1
	mov	w28, #14
	b	LBB9_243
LBB9_134:
	ldr	w9, [x8]
	ldrb	w8, [x8, #4]
	cmp	w8, #97
	mov	w8, #24934
	movk	w8, #29811, lsl #16
	ccmp	w9, w8, #0, eq
	b.ne	LBB9_263
	mov	w25, #0
	mov	w27, #5
	mov	w8, #1
	str	w8, [sp, #192]
	b	LBB9_149
LBB9_136:
	ldr	x8, [x8]
	mov	x9, #24946
	movk	x9, #25710, lsl #16
	movk	x9, #28015, lsl #32
	movk	x9, #13110, lsl #48
	cmp	x8, x9
	b.ne	LBB9_263
	mov	w25, #0
	str	wzr, [sp, #192]
	mov	w27, #0
	mov	w8, #63
	b	LBB9_150
LBB9_138:
	ldr	x9, [x8]
	ldrh	w8, [x8, #8]
	mov	x10, #25956
	movk	x10, #25459, lsl #16
	movk	x10, #28261, lsl #32
	movk	x10, #26980, lsl #48
	cmp	x9, x10
	mov	w9, #26478
	ccmp	w8, w9, #0, eq
	b.ne	LBB9_263
	mov	w25, #0
	str	wzr, [sp, #192]
	mov	w27, #3
	b	LBB9_149
LBB9_140:
	cmp	x9, #2
	b.ne	LBB9_263
	ldrh	w8, [x8]
	mov	w9, #12651
	cmp	w8, w9
	b.ne	LBB9_263
	mov	w25, #0
	str	wzr, [sp, #192]
	mov	w27, #0
	mov	w8, #1
	b	LBB9_150
LBB9_143:
	mov	x24, #0
LBB9_144:
Ltmp83:
	mov	x0, x24
	mov	x1, x21
	bl	__RNvNtCs8Hh7wWMBHrQ_5alloc7raw_vec12handle_error
Ltmp84:
	b	LBB9_293
LBB9_145:
	str	xzr, [sp, #72]
LBB9_146:
	ldr	x8, [sp, #32]
	str	x8, [sp, #240]
	ldr	w8, [sp, #152]
	strb	w8, [sp, #456]
	ldr	x8, [sp, #48]
	str	x8, [sp, #440]
	ldr	x8, [sp, #176]
	str	x8, [sp, #408]
Ltmp63:
	add	x1, x21, #1
	ldr	x0, [sp, #72]
	bl	__RNvNtCs8Hh7wWMBHrQ_5alloc7raw_vec12handle_error
Ltmp64:
	b	LBB9_293
LBB9_147:
	mov	w25, #0
	str	wzr, [sp, #192]
	mov	w27, #1
	b	LBB9_149
LBB9_148:
	mov	w25, #0
	str	wzr, [sp, #192]
	mov	w27, #0
LBB9_149:
	mov	w8, #27
LBB9_150:
	str	x8, [sp, #176]
	mov	w8, #150
LBB9_151:
	str	x8, [sp, #208]
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	w21, #3584
	mov	w24, #8
	mov	w0, #3584
	mov	w1, #8
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	cbz	x0, LBB9_144
	mov	x22, x0
	mov	x23, #0
	mov	w20, #64451
	movk	w20, #11, lsl #16
	b	LBB9_155
LBB9_153:
	ldr	x8, [sp, #240]
	add	x9, sp, #240
	ldur	q0, [x9, #8]
	add	x28, sp, #400
	str	q0, [x28, #160]
	ldr	q0, [x28]
	str	q0, [x28, #112]
	ldr	x9, [sp, #416]
	stur	x9, [x29, #-192]
	add	x23, x21, #1
LBB9_154:
	mov	w9, #56
	madd	x9, x21, x9, x22
	ldr	q0, [x28, #112]
	str	q0, [x9]
	ldur	x10, [x29, #-192]
	stp	x10, x8, [x9, #16]
	ldr	q0, [x28, #160]
	str	q0, [x9, #32]
	ldr	x8, [sp, #176]
	str	x8, [x9, #48]
	cmp	x23, #64
	b.eq	LBB9_178
LBB9_155:
	mov	x21, x23
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	ldr	x28, [sp, #208]
	mov	x0, x28
	mov	w1, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	cbz	x0, LBB9_265
	stp	x28, x0, [sp, #400]
	str	xzr, [sp, #416]
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	x0, x28
	mov	w1, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	cbz	x0, LBB9_266
	mov	x23, #0
	stp	x28, x0, [sp, #240]
	str	xzr, [sp, #256]
	b	LBB9_159
LBB9_158:
	ldr	x8, [sp, #248]
	strb	w24, [x8, x26]
	add	x8, x26, #1
	str	x8, [sp, #256]
	add	x23, x23, #1
	subs	x28, x28, #1
	b.eq	LBB9_174
LBB9_159:
	tbz	w25, #0, LBB9_161
	eor	x8, x20, x20, lsl #13
	eor	x8, x8, x8, lsr #7
	eor	x20, x8, x8, lsl #17
	mov	x8, #-1085102592571150096
	movk	x8, #61681
	mul	x8, x20, x8
	mov	x9, #1085102592571150095
	cmp	x8, x9
	b.ls	LBB9_173
LBB9_161:
	eor	x8, x20, x20, lsl #13
	eor	x8, x8, x8, lsr #7
	eor	x20, x8, x8, lsl #17
	and	x8, x8, #0x3
Lloh32:
	adrp	x9, l_anon.b8f6fedf4e81f24af0c924d0260478db.4@PAGE
Lloh33:
	add	x9, x9, l_anon.b8f6fedf4e81f24af0c924d0260478db.4@PAGEOFF
	ldrb	w24, [x9, x8]
	ldr	x26, [sp, #416]
	ldr	x8, [sp, #400]
	cmp	x26, x8
	b.ne	LBB9_163
LBB9_162:
Ltmp9:
	add	x0, sp, #400
	bl	__RNvMs4_NtCs8Hh7wWMBHrQ_5alloc7raw_vecINtB5_6RawVechE8grow_oneB7_
Ltmp10:
LBB9_163:
	mov	x8, #44049
	movk	x8, #52643, lsl #16
	movk	x8, #5371, lsl #32
	movk	x8, #3223, lsl #48
	umulh	x8, x23, x8
	sub	x9, x23, x8
	add	x8, x8, x9, lsr #1
	lsr	x8, x8, #5
	mov	w9, #61
	msub	x8, x8, x9, x23
	ldr	x9, [sp, #408]
	strb	w24, [x9, x26]
	add	x9, x26, #1
	str	x9, [sp, #416]
	mov	w24, #73
	cmp	w27, #2
	b.gt	LBB9_167
	cmp	w27, #1
	b.eq	LBB9_170
	cmp	w27, #2
	b.ne	LBB9_169
	add	w24, w8, #33
	ldr	x26, [sp, #256]
	ldr	x8, [sp, #240]
	cmp	x26, x8
	b.ne	LBB9_158
	b	LBB9_171
LBB9_167:
	cmp	w27, #3
	b.eq	LBB9_172
	cmp	w27, #5
	b.eq	LBB9_170
LBB9_169:
	eor	x8, x20, x20, lsl #13
	eor	x8, x8, x8, lsr #7
	eor	x20, x8, x8, lsl #17
	mov	x8, #44049
	movk	x8, #52643, lsl #16
	movk	x8, #5371, lsl #32
	movk	x8, #3223, lsl #48
	umulh	x8, x20, x8
	sub	w9, w20, w8
	add	w8, w8, w9, lsr #1
	lsr	w8, w8, #5
	mov	w9, #61
	msub	w8, w8, w9, w20
	add	w24, w8, #33
LBB9_170:
	ldr	x26, [sp, #256]
	ldr	x8, [sp, #240]
	cmp	x26, x8
	b.ne	LBB9_158
LBB9_171:
Ltmp11:
	add	x0, sp, #240
	bl	__RNvMs4_NtCs8Hh7wWMBHrQ_5alloc7raw_vecINtB5_6RawVechE8grow_oneB7_
Ltmp12:
	b	LBB9_158
LBB9_172:
	mov	w9, #93
	sub	w24, w9, w8
	ldr	x26, [sp, #256]
	ldr	x8, [sp, #240]
	cmp	x26, x8
	b.eq	LBB9_171
	b	LBB9_158
LBB9_173:
	mov	w24, #78
	ldr	x26, [sp, #416]
	ldr	x8, [sp, #400]
	cmp	x26, x8
	b.eq	LBB9_162
	b	LBB9_163
LBB9_174:
	ldr	w8, [sp, #192]
	tbz	w8, #0, LBB9_153
	add	x28, sp, #400
	ldr	q0, [x28]
	str	q0, [x28, #112]
	ldr	x8, [sp, #416]
	stur	x8, [x29, #-192]
	ldr	x1, [sp, #240]
	add	x23, x21, #1
	cbz	x1, LBB9_177
	ldr	x0, [sp, #248]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_177:
	mov	x8, #-1
	b	LBB9_154
LBB9_178:
	cmp	x19, #4
	b.lo	LBB9_286
	ldr	x13, [sp, #144]
	ldp	x9, x10, [x13, #80]
	cmp	x10, #1
	b.eq	LBB9_182
	cbz	x10, LBB9_287
	ldrb	w11, [x9]
	b	LBB9_184
LBB9_182:
	ldrb	w11, [x9]
	mov	w8, #1
	cmp	w11, #43
	b.eq	LBB9_240
	cmp	w11, #45
	b.eq	LBB9_240
LBB9_184:
	cmp	w11, #43
	cset	w11, eq
	cinc	x8, x9, eq
	sub	x9, x10, x11
	cmp	x9, #17
	b.hs	LBB9_189
	mov	x21, #0
	cbz	x9, LBB9_194
	mov	w10, #10
LBB9_187:
	ldrb	w11, [x8], #1
	sub	w11, w11, #48
	cmp	w11, #9
	b.hi	LBB9_267
	mul	x12, x21, x10
	add	x21, x12, w11, uxtw
	subs	x9, x9, #1
	b.ne	LBB9_187
	b	LBB9_194
LBB9_189:
	mov	x21, #0
	mov	w10, #10
LBB9_190:
	ldrb	w11, [x8], #1
	umulh	x12, x21, x10
	cmp	xzr, x12
	b.ne	LBB9_238
	sub	w11, w11, #48
	cmp	w11, #10
	b.hs	LBB9_267
	add	x12, x21, x21, lsl #2
	lsl	x12, x12, #1
	adds	x21, x12, w11, uxtw
	b.hs	LBB9_239
	sub	x9, x9, #1
	cbnz	x9, LBB9_190
LBB9_194:
	ldr	x8, [x13, #40]
Lloh34:
	adrp	x23, __RNvCs4ke2dbba7n7_5micro9candidate@PAGE
Lloh35:
	add	x23, x23, __RNvCs4ke2dbba7n7_5micro9candidate@PAGEOFF
	cmp	x8, #8
	b.ne	LBB9_196
	ldr	x8, [x13, #32]
	ldr	x8, [x8]
Lloh36:
	adrp	x9, __RNvCs4ke2dbba7n7_5micro8baseline@PAGE
Lloh37:
	add	x9, x9, __RNvCs4ke2dbba7n7_5micro8baseline@PAGEOFF
	mov	x10, #24930
	movk	x10, #25971, lsl #16
	movk	x10, #26988, lsl #32
	movk	x10, #25966, lsl #48
	cmp	x8, x10
	csel	x23, x23, x9, ne
LBB9_196:
Ltmp18:
	bl	__RNvMNtCsdnanKjkF2cC_3std4timeNtB2_7Instant3now
Ltmp19:
	stur	x0, [x29, #-160]
	stur	w1, [x29, #-152]
	stur	xzr, [x29, #-248]
	cbz	x21, LBB9_224
	mov	x9, #0
	add	x20, sp, #240
Lloh38:
	adrp	x8, lCPI9_0@PAGE
Lloh39:
	ldr	q0, [x8, lCPI9_0@PAGEOFF]
	str	q0, [sp, #208]
Lloh40:
	adrp	x8, lCPI9_1@PAGE
Lloh41:
	ldr	q0, [x8, lCPI9_1@PAGEOFF]
	str	q0, [sp, #192]
	sub	x25, x29, #208
Lloh42:
	adrp	x8, lCPI9_2@PAGE
Lloh43:
	ldr	q0, [x8, lCPI9_2@PAGEOFF]
	str	q0, [sp, #176]
	add	x26, sp, #400
Lloh44:
	adrp	x8, lCPI9_3@PAGE
Lloh45:
	ldr	q0, [x8, lCPI9_3@PAGEOFF]
	str	q0, [sp, #160]
	sub	x27, x29, #240
	b	LBB9_200
LBB9_199:
	ldr	x9, [sp, #152]
	cmp	x9, x21
	b.eq	LBB9_224
LBB9_200:
	mov	x24, #0
	add	x9, x9, #1
	str	x9, [sp, #152]
	b	LBB9_202
LBB9_201:
	add	x24, x24, #56
	cmp	x24, #3584
	b.eq	LBB9_199
LBB9_202:
	add	x8, x22, x24
	ldp	x9, x10, [x8, #8]
	stp	x9, x10, [x29, #-208]
	; InlineAsm Start
	; InlineAsm End
	ldr	x9, [x8, #24]
	cmn	x9, #1
	b.eq	LBB9_204
	ldp	x9, x10, [x8, #32]
	b	LBB9_205
LBB9_204:
	mov	x9, #0
LBB9_205:
	stp	x9, x10, [sp, #400]
	; InlineAsm Start
	; InlineAsm End
	ldr	x8, [x8, #48]
	stur	x8, [x29, #-240]
	; InlineAsm Start
	; InlineAsm End
	ldp	x0, x1, [x29, #-208]
	ldp	x2, x3, [sp, #400]
	ldur	x4, [x29, #-240]
Ltmp20:
	add	x8, sp, #240
	blr	x23
Ltmp21:
	ldr	x8, [sp, #240]
	ldp	q9, q8, [sp, #192]
	cbnz	x8, LBB9_236
	ldur	q0, [x20, #8]
	str	q0, [x28]
	ldur	x8, [x20, #24]
	str	x8, [sp, #416]
	ldur	x8, [x29, #-248]
	; InlineAsm Start
	; InlineAsm End
	ldp	x0, x9, [sp, #408]
	cbz	x9, LBB9_210
	cmp	x9, #8
	ldp	q11, q10, [sp, #160]
	b.hs	LBB9_211
	mov	x10, #0
	mov	x12, #0
	b	LBB9_220
LBB9_210:
	mov	x12, #0
	b	LBB9_222
LBB9_211:
	cmp	x9, #32
	b.hs	LBB9_213
	mov	x10, #0
	mov	x12, #0
	b	LBB9_217
LBB9_213:
	movi.2d	v0, #0000000000000000
	and	x11, x9, #0x18
	movi.2d	v1, #0000000000000000
	and	x10, x9, #0xffffffffffffffe0
	movi.2d	v2, #0000000000000000
	add	x12, x0, #16
	movi.2d	v3, #0000000000000000
	and	x13, x9, #0xffffffffffffffe0
	movi.2d	v16, #0000000000000000
	movi.2d	v4, #0000000000000000
	movi.2d	v6, #0000000000000000
	movi.2d	v5, #0000000000000000
	movi.2d	v18, #0000000000000000
	movi.2d	v7, #0000000000000000
	movi.2d	v19, #0000000000000000
	movi.2d	v22, #0000000000000000
	movi.2d	v17, #0000000000000000
	movi.2d	v21, #0000000000000000
	movi.2d	v20, #0000000000000000
	movi.2d	v23, #0000000000000000
LBB9_214:
	ldp	q24, q25, [x12, #-16]
	tbl.16b	v26, { v24 }, v8
	tbl.16b	v27, { v24 }, v9
	tbl.16b	v28, { v24 }, v10
	tbl.16b	v24, { v24 }, v11
	tbl.16b	v29, { v25 }, v8
	tbl.16b	v30, { v25 }, v9
	tbl.16b	v31, { v25 }, v10
	tbl.16b	v25, { v25 }, v11
	uaddw2.2d	v2, v2, v27
	uaddw2.2d	v16, v16, v26
	uaddw.2d	v3, v3, v26
	uaddw.2d	v1, v1, v27
	uaddw.2d	v4, v4, v28
	uaddw2.2d	v6, v6, v28
	uaddw.2d	v5, v5, v24
	uaddw2.2d	v18, v18, v24
	uaddw2.2d	v0, v0, v30
	uaddw2.2d	v22, v22, v29
	uaddw.2d	v19, v19, v29
	uaddw.2d	v7, v7, v30
	uaddw.2d	v17, v17, v31
	uaddw2.2d	v21, v21, v31
	uaddw.2d	v20, v20, v25
	add	x12, x12, #32
	uaddw2.2d	v23, v23, v25
	subs	x13, x13, #32
	b.ne	LBB9_214
	add.2d	v16, v22, v16
	add.2d	v18, v23, v18
	add.2d	v0, v0, v2
	add.2d	v2, v21, v6
	add.2d	v3, v19, v3
	add.2d	v5, v20, v5
	add.2d	v1, v7, v1
	add.2d	v4, v17, v4
	add.2d	v1, v1, v4
	add.2d	v3, v3, v5
	add.2d	v1, v1, v3
	add.2d	v0, v0, v2
	add.2d	v2, v16, v18
	add.2d	v0, v0, v2
	add.2d	v0, v1, v0
	addp.2d	d0, v0
	fmov	x12, d0
	cmp	x9, x10
	b.eq	LBB9_222
	cbz	x11, LBB9_220
LBB9_217:
	mov	x13, x10
	and	x10, x9, #0xfffffffffffffff8
	fmov	d0, x12
	movi.2d	v1, #0000000000000000
	sub	x11, x13, x10
	add	x12, x0, x13
	movi.2d	v2, #0000000000000000
	movi.2d	v3, #0000000000000000
LBB9_218:
	ldr	d4, [x12], #8
	tbl.16b	v5, { v4 }, v8
	tbl.16b	v4, { v4 }, v9
	uaddw2.2d	v3, v3, v5
	uaddw2.2d	v2, v2, v4
	uaddw.2d	v1, v1, v5
	uaddw.2d	v0, v0, v4
	adds	x11, x11, #8
	b.ne	LBB9_218
	add.2d	v0, v0, v1
	add.2d	v1, v2, v3
	add.2d	v0, v0, v1
	addp.2d	d0, v0
	fmov	x12, d0
	cmp	x9, x10
	b.eq	LBB9_222
LBB9_220:
	sub	x9, x9, x10
	add	x10, x0, x10
LBB9_221:
	ldrb	w11, [x10], #1
	add	x12, x12, x11
	subs	x9, x9, #1
	b.ne	LBB9_221
LBB9_222:
	add	x8, x12, x8
	stur	x8, [x29, #-248]
	ldr	x1, [sp, #400]
	cbz	x1, LBB9_201
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB9_201
LBB9_224:
Ltmp26:
	sub	x0, x29, #160
	ldr	x20, [sp, #144]
	bl	__RNvMNtCsdnanKjkF2cC_3std4timeNtB2_7Instant7elapsed
Ltmp27:
	add	x8, x20, #24
	add	x9, x20, #48
	str	x0, [sp, #400]
	str	w1, [sp, #408]
Lloh46:
	adrp	x10, __RNvXsq_NtCs8Hh7wWMBHrQ_5alloc6stringNtB5_6StringNtNtCs3bJEMBXHbwl_4core3fmt7Display3fmt@PAGE
Lloh47:
	add	x10, x10, __RNvXsq_NtCs8Hh7wWMBHrQ_5alloc6stringNtB5_6StringNtNtCs3bJEMBXHbwl_4core3fmt7Display3fmt@PAGEOFF
	stp	x8, x10, [sp, #240]
	stp	x9, x10, [sp, #256]
	add	x8, sp, #400
Lloh48:
	adrp	x9, __RNvXsa_NtCs3bJEMBXHbwl_4core4timeNtB5_8DurationNtNtB7_3fmt5Debug3fmt@GOTPAGE
Lloh49:
	ldr	x9, [x9, __RNvXsa_NtCs3bJEMBXHbwl_4core4timeNtB5_8DurationNtNtB7_3fmt5Debug3fmt@GOTPAGEOFF]
	stp	x8, x9, [sp, #272]
	sub	x8, x29, #248
Lloh50:
	adrp	x9, __RNvXsd_NtNtNtCs3bJEMBXHbwl_4core3fmt3num3impyNtB9_7Display3fmt@GOTPAGE
Lloh51:
	ldr	x9, [x9, __RNvXsd_NtNtNtCs3bJEMBXHbwl_4core3fmt3num3impyNtB9_7Display3fmt@GOTPAGEOFF]
	stp	x8, x9, [sp, #288]
Ltmp28:
Lloh52:
	adrp	x0, l_anon.b8f6fedf4e81f24af0c924d0260478db.9@PAGE
Lloh53:
	add	x0, x0, l_anon.b8f6fedf4e81f24af0c924d0260478db.9@PAGEOFF
	add	x1, sp, #240
	bl	__RNvNtNtCsdnanKjkF2cC_3std2io5stdio6__print
Ltmp29:
	mov	x20, #0
	b	LBB9_228
LBB9_227:
	add	x20, x20, #56
	cmp	x20, #3584
	b.eq	LBB9_232
LBB9_228:
	ldr	x1, [x22, x20]
	cbz	x1, LBB9_230
	add	x8, x22, x20
	ldr	x0, [x8, #8]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_230:
	add	x8, x22, x20
	ldr	x1, [x8, #24]
	cmp	x1, #1
	b.lt	LBB9_227
	ldr	x0, [x8, #32]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB9_227
LBB9_232:
	mov	x0, x22
	mov	w1, #3584
	mov	w2, #8
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	ldr	x8, [sp, #144]
	add	x20, x8, #8
	b	LBB9_234
LBB9_233:
	add	x20, x20, #24
	subs	x19, x19, #1
	b.eq	LBB9_273
LBB9_234:
	ldur	x1, [x20, #-8]
	cbz	x1, LBB9_233
	ldr	x0, [x20]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB9_233
LBB9_236:
	ldur	q0, [x20, #8]
	str	q0, [x28]
	ldur	x8, [x20, #24]
	str	x8, [sp, #416]
Ltmp23:
Lloh54:
	adrp	x0, l_anon.b8f6fedf4e81f24af0c924d0260478db.29@PAGE
Lloh55:
	add	x0, x0, l_anon.b8f6fedf4e81f24af0c924d0260478db.29@PAGEOFF
Lloh56:
	adrp	x3, l_anon.b8f6fedf4e81f24af0c924d0260478db.28@PAGE
Lloh57:
	add	x3, x3, l_anon.b8f6fedf4e81f24af0c924d0260478db.28@PAGEOFF
Lloh58:
	adrp	x4, l_anon.b8f6fedf4e81f24af0c924d0260478db.10@PAGE
Lloh59:
	add	x4, x4, l_anon.b8f6fedf4e81f24af0c924d0260478db.10@PAGEOFF
	add	x2, sp, #400
	mov	w1, #43
	bl	__RNvNtCs3bJEMBXHbwl_4core6result13unwrap_failed
Ltmp24:
	b	LBB9_293
LBB9_237:
	mov	w25, #0
	str	wzr, [sp, #192]
	mov	w27, #0
	mov	w8, #31
	str	x8, [sp, #176]
	mov	w8, #300
	b	LBB9_151
LBB9_238:
	sub	w8, w11, #48
	cmp	w8, #10
	mov	w8, #1
	cinc	w8, w8, lo
	b	LBB9_240
LBB9_239:
	mov	w8, #2
LBB9_240:
	strb	w8, [sp, #240]
Ltmp16:
Lloh60:
	adrp	x0, l_anon.b8f6fedf4e81f24af0c924d0260478db.29@PAGE
Lloh61:
	add	x0, x0, l_anon.b8f6fedf4e81f24af0c924d0260478db.29@PAGEOFF
Lloh62:
	adrp	x3, l_anon.b8f6fedf4e81f24af0c924d0260478db.30@PAGE
Lloh63:
	add	x3, x3, l_anon.b8f6fedf4e81f24af0c924d0260478db.30@PAGEOFF
Lloh64:
	adrp	x4, l_anon.b8f6fedf4e81f24af0c924d0260478db.8@PAGE
Lloh65:
	add	x4, x4, l_anon.b8f6fedf4e81f24af0c924d0260478db.8@PAGEOFF
	add	x2, sp, #240
	mov	w1, #43
	bl	__RNvNtCs3bJEMBXHbwl_4core6result13unwrap_failed
Ltmp17:
	b	LBB9_293
LBB9_241:
	ldr	x8, [sp, #32]
	str	x8, [sp, #240]
	ldr	w8, [sp, #152]
	strb	w8, [sp, #456]
	ldr	x8, [sp, #48]
	str	x8, [sp, #440]
	ldr	x8, [sp, #176]
	str	x8, [sp, #408]
	add	x8, sp, #384
Lloh66:
	adrp	x9, __RNvXsi_NtNtNtCs3bJEMBXHbwl_4core3fmt3num3impjNtB9_7Display3fmt@GOTPAGE
Lloh67:
	ldr	x9, [x9, __RNvXsi_NtNtNtCs3bJEMBXHbwl_4core3fmt3num3impjNtB9_7Display3fmt@GOTPAGEOFF]
	stp	x8, x9, [x29, #-208]
Lloh68:
	adrp	x8, __RNvXs9_NtNtNtCs3bJEMBXHbwl_4core3fmt3num3implNtB9_7Display3fmt@GOTPAGE
Lloh69:
	ldr	x8, [x8, __RNvXs9_NtNtNtCs3bJEMBXHbwl_4core3fmt3num3implNtB9_7Display3fmt@GOTPAGEOFF]
	add	x10, sp, #396
	stp	x10, x8, [x29, #-192]
	sub	x8, x29, #248
	stp	x8, x9, [x29, #-176]
Ltmp51:
Lloh70:
	adrp	x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.15@PAGE
Lloh71:
	add	x2, x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.15@PAGEOFF
Lloh72:
	adrp	x4, l_anon.b8f6fedf4e81f24af0c924d0260478db.16@PAGE
Lloh73:
	add	x4, x4, l_anon.b8f6fedf4e81f24af0c924d0260478db.16@PAGEOFF
	sub	x0, x29, #240
	sub	x1, x29, #160
	sub	x3, x29, #208
	bl	__RINvNtCs3bJEMBXHbwl_4core9panicking13assert_failedINtNtB4_6result6ResultINtNtCs8Hh7wWMBHrQ_5alloc3vec3VechENtNtB1d_6string6StringEBM_ECs4ke2dbba7n7_5micro
Ltmp52:
	b	LBB9_293
LBB9_242:
	add	w20, w20, #1
	mov	w8, #10000
	cmp	w20, w8
	b.eq	LBB9_268
LBB9_243:
	ldr	x8, [sp, #16]
	eor	x8, x8, x8, lsl #13
	eor	x8, x8, x8, lsr #7
	eor	x8, x8, x8, lsl #17
	mov	x9, #14855
	movk	x9, #41069, lsl #16
	movk	x9, #1747, lsl #32
	movk	x9, #27962, lsl #48
	umulh	x9, x8, x9
	lsr	x9, x9, #8
	mov	w10, #600
	msub	x21, x9, x10, x8
	eor	x8, x8, x8, lsl #13
	eor	x8, x8, x8, lsr #7
	eor	x26, x8, x8, lsl #17
	cbz	x21, LBB9_251
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	x0, x21
	mov	w1, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	cbz	x0, LBB9_291
	mov	x22, x0
	mov	x8, #0
	mov	x12, x26
Lloh74:
	adrp	x10, l_anon.b8f6fedf4e81f24af0c924d0260478db.12@PAGE
Lloh75:
	add	x10, x10, l_anon.b8f6fedf4e81f24af0c924d0260478db.12@PAGEOFF
	mov	x11, #18725
	movk	x11, #9362, lsl #16
	movk	x11, #37449, lsl #32
	movk	x11, #18724, lsl #48
LBB9_246:
	eor	x9, x12, x12, lsl #13
	eor	x9, x9, x9, lsr #7
	eor	x12, x9, x9, lsl #17
	lsr	x9, x12, #1
	umulh	x9, x9, x11
	lsr	x9, x9, #1
	msub	x9, x9, x28, x12
	ldrb	w9, [x10, x9]
	strb	w9, [x22, x8]
	add	x8, x8, #1
	cmp	x21, x8
	b.ne	LBB9_246
	mov	x23, x12
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	x0, x21
	mov	w1, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	cbz	x0, LBB9_292
	mov	x25, x0
	mov	x8, #0
LBB9_249:
	eor	x9, x23, x23, lsl #13
	eor	x9, x9, x9, lsr #7
	strb	w9, [x25, x8]
	add	x8, x8, #1
	eor	x23, x9, x9, lsl #17
	cmp	x21, x8
	b.ne	LBB9_249
	str	x23, [sp, #16]
	b	LBB9_252
LBB9_251:
	mov	w22, #1
	str	x26, [sp, #16]
	mov	w25, #1
LBB9_252:
Ltmp72:
	mov	x8, #-3689348814741910324
	movk	x8, #52429
	umulh	x8, x26, x8
	lsr	x8, x8, #6
	mov	w9, #80
	msub	x26, x8, x9, x26
	add	x8, sp, #400
	mov	x0, x22
	mov	x1, x21
	mov	x2, x25
	mov	x3, x21
	mov	x4, x26
	bl	__RNvCs4ke2dbba7n7_5micro8baseline
Ltmp73:
Ltmp75:
	add	x8, sp, #240
	mov	x0, x22
	mov	x1, x21
	mov	x2, x25
	mov	x3, x21
	mov	x4, x26
	bl	__RNvCs4ke2dbba7n7_5micro9candidate
Ltmp76:
	ldr	x23, [sp, #400]
	ldr	x8, [sp, #240]
	cmp	x23, x8
	b.ne	LBB9_288
	ldr	x2, [sp, #424]
	ldr	x8, [sp, #264]
	cmp	x2, x8
	b.ne	LBB9_288
	ldr	x26, [sp, #256]
	ldr	x27, [sp, #416]
	mov	x0, x27
	mov	x1, x26
	bl	_memcmp
	cbnz	w0, LBB9_288
	ldr	x1, [sp, #248]
	cbz	x1, LBB9_259
	mov	x0, x26
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_259:
	ldr	x1, [sp, #408]
	cbz	x1, LBB9_261
	mov	x0, x27
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_261:
	ldr	x8, [sp, #208]
	add	x8, x8, #1
	str	x8, [sp, #208]
	str	x8, [sp, #232]
	cbz	x21, LBB9_242
	mov	x0, x25
	mov	x1, x21
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	mov	x0, x22
	mov	x1, x21
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB9_242
LBB9_263:
Ltmp37:
Lloh76:
	adrp	x0, l_anon.b8f6fedf4e81f24af0c924d0260478db.17@PAGE
Lloh77:
	add	x0, x0, l_anon.b8f6fedf4e81f24af0c924d0260478db.17@PAGEOFF
Lloh78:
	adrp	x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.18@PAGE
Lloh79:
	add	x2, x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.18@PAGEOFF
	mov	w1, #9
	bl	__RNvNtCs3bJEMBXHbwl_4core9panicking9panic_fmt
Ltmp38:
	b	LBB9_293
LBB9_264:
	ldr	x8, [sp, #32]
	str	x8, [sp, #240]
	ldr	w8, [sp, #152]
	strb	w8, [sp, #456]
	ldr	x8, [sp, #48]
	str	x8, [sp, #440]
	ldr	x8, [sp, #176]
	str	x8, [sp, #408]
Ltmp60:
Lloh80:
	adrp	x4, l_anon.b8f6fedf4e81f24af0c924d0260478db.14@PAGE
Lloh81:
	add	x4, x4, l_anon.b8f6fedf4e81f24af0c924d0260478db.14@PAGEOFF
	sub	x0, x29, #160
	sub	x1, x29, #208
	mov	x2, #0
	bl	__RINvNtCs3bJEMBXHbwl_4core9panicking13assert_failedINtNtB4_6result6ResultINtNtCs8Hh7wWMBHrQ_5alloc3vec3VechENtNtB1d_6string6StringEBM_ECs4ke2dbba7n7_5micro
Ltmp61:
	b	LBB9_293
LBB9_265:
Ltmp34:
	mov	w0, #1
	mov	x1, x28
	bl	__RNvNtCs8Hh7wWMBHrQ_5alloc7raw_vec12handle_error
Ltmp35:
	b	LBB9_293
LBB9_266:
Ltmp31:
	mov	w0, #1
	mov	x1, x28
	bl	__RNvNtCs8Hh7wWMBHrQ_5alloc7raw_vec12handle_error
Ltmp32:
	b	LBB9_293
LBB9_267:
	mov	w8, #1
	b	LBB9_240
LBB9_268:
Lloh82:
	adrp	x8, __RNvXsi_NtNtNtCs3bJEMBXHbwl_4core3fmt3num3impjNtB9_7Display3fmt@GOTPAGE
Lloh83:
	ldr	x8, [x8, __RNvXsi_NtNtNtCs3bJEMBXHbwl_4core3fmt3num3impjNtB9_7Display3fmt@GOTPAGEOFF]
	add	x9, sp, #232
	stp	x9, x8, [sp, #240]
Ltmp81:
Lloh84:
	adrp	x0, l_anon.b8f6fedf4e81f24af0c924d0260478db.11@PAGE
Lloh85:
	add	x0, x0, l_anon.b8f6fedf4e81f24af0c924d0260478db.11@PAGEOFF
	add	x1, sp, #240
	ldr	x20, [sp, #144]
	bl	__RNvNtNtCsdnanKjkF2cC_3std2io5stdio6__print
Ltmp82:
	add	x20, x20, #8
	b	LBB9_271
LBB9_270:
	add	x20, x20, #24
	subs	x19, x19, #1
	b.eq	LBB9_273
LBB9_271:
	ldur	x1, [x20, #-8]
	cbz	x1, LBB9_270
	ldr	x0, [x20]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB9_270
LBB9_273:
	ldr	x8, [sp, #136]
	cbz	x8, LBB9_275
	add	x8, x8, x8, lsl #1
	lsl	x1, x8, #3
	ldr	x0, [sp, #144]
	mov	w2, #8
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_275:
	add	sp, sp, #608
	.cfi_def_cfa wsp, 128
	ldp	x29, x30, [sp, #112]
	ldp	x20, x19, [sp, #96]
	ldp	x22, x21, [sp, #80]
	ldp	x24, x23, [sp, #64]
	ldp	x26, x25, [sp, #48]
	ldp	x28, x27, [sp, #32]
	ldp	d9, d8, [sp, #16]
	ldp	d11, d10, [sp], #128
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	.cfi_restore w19
	.cfi_restore w20
	.cfi_restore w21
	.cfi_restore w22
	.cfi_restore w23
	.cfi_restore w24
	.cfi_restore w25
	.cfi_restore w26
	.cfi_restore w27
	.cfi_restore w28
	.cfi_restore b8
	.cfi_restore b9
	.cfi_restore b10
	.cfi_restore b11
	ret
LBB9_276:
	.cfi_restore_state
	ldr	x8, [sp, #408]
	ldr	x9, [sp, #424]
	subs	x9, x9, x8
	b.ne	LBB9_281
LBB9_277:
	ldr	x8, [sp, #416]
	cbz	x8, LBB9_279
	ldr	x0, [sp, #400]
	add	x8, x8, x8, lsl #1
	lsl	x1, x8, #3
	mov	w2, #8
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_279:
	mov	x19, #0
	mov	w8, #8
	stp	xzr, x8, [sp, #136]
LBB9_280:
Ltmp89:
Lloh86:
	adrp	x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.5@PAGE
Lloh87:
	add	x2, x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.5@PAGEOFF
	mov	w0, #1
	mov	x1, x19
	bl	__RNvNtCs3bJEMBXHbwl_4core9panicking18panic_bounds_check
Ltmp90:
	b	LBB9_293
LBB9_281:
	mov	x10, #-6148914691236517206
	movk	x10, #43691
	umulh	x9, x9, x10
	lsr	x19, x9, #4
	add	x20, x8, #8
	b	LBB9_283
LBB9_282:
	add	x20, x20, #24
	subs	x19, x19, #1
	b.eq	LBB9_277
LBB9_283:
	ldur	x1, [x20, #-8]
	cbz	x1, LBB9_282
	ldr	x0, [x20]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB9_282
LBB9_285:
Ltmp39:
Lloh88:
	adrp	x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.6@PAGE
Lloh89:
	add	x2, x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.6@PAGEOFF
	mov	w0, #2
	mov	w1, #2
	bl	__RNvNtCs3bJEMBXHbwl_4core9panicking18panic_bounds_check
Ltmp40:
	b	LBB9_293
LBB9_286:
Ltmp14:
Lloh90:
	adrp	x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.7@PAGE
Lloh91:
	add	x2, x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.7@PAGEOFF
	mov	w0, #3
	mov	w1, #3
	bl	__RNvNtCs3bJEMBXHbwl_4core9panicking18panic_bounds_check
Ltmp15:
	b	LBB9_293
LBB9_287:
	mov	w8, #0
	b	LBB9_240
LBB9_288:
Ltmp78:
Lloh92:
	adrp	x4, l_anon.b8f6fedf4e81f24af0c924d0260478db.13@PAGE
Lloh93:
	add	x4, x4, l_anon.b8f6fedf4e81f24af0c924d0260478db.13@PAGEOFF
	add	x0, sp, #400
	add	x1, sp, #240
	mov	x2, #0
	bl	__RINvNtCs3bJEMBXHbwl_4core9panicking13assert_failedINtNtB4_6result6ResultINtNtCs8Hh7wWMBHrQ_5alloc3vec3VechENtNtB1d_6string6StringEBM_ECs4ke2dbba7n7_5micro
Ltmp79:
	b	LBB9_293
LBB9_289:
	ldr	x8, [sp, #32]
	str	x8, [sp, #240]
Ltmp66:
	mov	w0, #1
	mov	x1, x21
	bl	__RNvNtCs8Hh7wWMBHrQ_5alloc7raw_vec12handle_error
Ltmp67:
	b	LBB9_293
LBB9_290:
	mov	w24, #1
	b	LBB9_144
LBB9_291:
	ldr	x20, [sp, #144]
	b	LBB9_144
LBB9_292:
Ltmp69:
	mov	w0, #1
	mov	x1, x21
	bl	__RNvNtCs8Hh7wWMBHrQ_5alloc7raw_vec12handle_error
Ltmp70:
LBB9_293:
	brk	#0x1
LBB9_294:
Ltmp71:
	mov	x23, x0
	b	LBB9_306
LBB9_295:
Ltmp77:
	mov	x23, x0
	b	LBB9_302
LBB9_296:
Ltmp74:
	mov	x23, x0
	b	LBB9_303
LBB9_297:
Ltmp59:
	mov	x23, x0
	ldr	x8, [sp, #32]
	str	x8, [sp, #240]
	ldr	w8, [sp, #152]
	strb	w8, [sp, #456]
	ldr	x8, [sp, #48]
	str	x8, [sp, #440]
	ldr	x8, [sp, #176]
	str	x8, [sp, #408]
	b	LBB9_322
LBB9_298:
Ltmp56:
	mov	x23, x0
	ldr	x8, [sp, #32]
	str	x8, [sp, #240]
	ldr	w8, [sp, #152]
	strb	w8, [sp, #456]
	ldr	x8, [sp, #48]
	str	x8, [sp, #440]
	ldr	x8, [sp, #176]
	str	x8, [sp, #408]
	b	LBB9_324
LBB9_299:
Ltmp68:
	mov	x23, x0
	ldr	x20, [sp, #144]
	b	LBB9_350
LBB9_300:
Ltmp80:
	mov	x23, x0
	ldr	x1, [sp, #248]
	cbz	x1, LBB9_302
	ldr	x0, [sp, #256]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_302:
	ldr	x1, [sp, #408]
	cbnz	x1, LBB9_304
LBB9_303:
	cbnz	x21, LBB9_305
	b	LBB9_338
LBB9_304:
	ldr	x0, [sp, #416]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	cbz	x21, LBB9_338
LBB9_305:
	mov	x0, x25
	mov	x1, x21
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_306:
	mov	x0, x22
	mov	x1, x21
	mov	w2, #1
	b	LBB9_337
LBB9_307:
Ltmp50:
	mov	x23, x0
	ldp	x24, x8, [sp, #24]
	str	x8, [sp, #240]
	ldr	w8, [sp, #152]
	strb	w8, [sp, #456]
	ldr	x8, [sp, #48]
	str	x8, [sp, #440]
	ldr	x8, [sp, #176]
	str	x8, [sp, #408]
	ldr	x20, [sp, #144]
	b	LBB9_328
LBB9_308:
Ltmp47:
	mov	x23, x0
	ldr	x8, [sp, #32]
	str	x8, [sp, #240]
	ldr	w8, [sp, #152]
	strb	w8, [sp, #456]
	ldr	x8, [sp, #48]
	str	x8, [sp, #440]
	ldr	x8, [sp, #176]
	str	x8, [sp, #408]
	b	LBB9_348
LBB9_309:
Ltmp2:
	mov	x23, x0
	b	LBB9_366
LBB9_310:
Ltmp91:
	mov	x23, x0
	cbnz	x19, LBB9_313
LBB9_311:
	ldp	x8, x0, [sp, #136]
	cbz	x8, LBB9_368
	add	x8, x8, x8, lsl #1
	lsl	x1, x8, #3
	mov	w2, #8
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	mov	x0, x23
	bl	__Unwind_Resume
LBB9_313:
	mov	w19, #1
	b	LBB9_338
LBB9_314:
Ltmp8:
	mov	x23, x0
	cbz	x21, LBB9_319
	mov	x0, x22
	mov	x1, x21
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	add	x0, sp, #240
	bl	__RINvNtCs3bJEMBXHbwl_4core3ptr9drop_glueNtNtCsdnanKjkF2cC_3std3env4ArgsECs4ke2dbba7n7_5micro
	sub	x0, x29, #160
	bl	__RINvNtCs3bJEMBXHbwl_4core3ptr9drop_glueINtNtCs8Hh7wWMBHrQ_5alloc3vec3VecNtNtBG_6string6StringEECs4ke2dbba7n7_5micro
	mov	x0, x23
	bl	__Unwind_Resume
LBB9_316:
Ltmp33:
	mov	x23, x0
	ldr	x1, [sp, #400]
	cbz	x1, LBB9_333
	b	LBB9_335
LBB9_317:
Ltmp36:
	mov	x23, x0
	cbz	x21, LBB9_336
	b	LBB9_339
LBB9_318:
Ltmp5:
	mov	x23, x0
LBB9_319:
	add	x0, sp, #240
	bl	__RINvNtCs3bJEMBXHbwl_4core3ptr9drop_glueNtNtCsdnanKjkF2cC_3std3env4ArgsECs4ke2dbba7n7_5micro
	sub	x0, x29, #160
	bl	__RINvNtCs3bJEMBXHbwl_4core3ptr9drop_glueINtNtCs8Hh7wWMBHrQ_5alloc3vec3VecNtNtBG_6string6StringEECs4ke2dbba7n7_5micro
	mov	x0, x23
	bl	__Unwind_Resume
LBB9_320:
Ltmp62:
	mov	x23, x0
	ldur	x1, [x29, #-200]
	cbz	x1, LBB9_322
	ldur	x0, [x29, #-192]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_322:
	ldur	x1, [x29, #-152]
	cbz	x1, LBB9_324
	ldur	x0, [x29, #-144]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_324:
	add	x1, x21, #1
	mov	x0, x26
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB9_348
LBB9_325:
Ltmp22:
	b	LBB9_346
LBB9_326:
Ltmp53:
	mov	x23, x0
	ldur	x1, [x29, #-152]
	ldr	x20, [sp, #144]
	ldr	x24, [sp, #24]
	cbz	x1, LBB9_328
	ldur	x0, [x29, #-144]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_328:
	ldur	x1, [x29, #-232]
	cbz	x1, LBB9_330
	ldur	x0, [x29, #-224]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_330:
	tbz	w24, #0, LBB9_349
	b	LBB9_352
LBB9_331:
Ltmp13:
	mov	x23, x0
	ldr	x1, [sp, #240]
	cbnz	x1, LBB9_334
	ldr	x1, [sp, #400]
	cbnz	x1, LBB9_335
LBB9_333:
	cbz	x21, LBB9_336
	b	LBB9_339
LBB9_334:
	ldr	x0, [sp, #248]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	ldr	x1, [sp, #400]
	cbz	x1, LBB9_333
LBB9_335:
	ldr	x0, [sp, #408]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	cbnz	x21, LBB9_339
LBB9_336:
	mov	x0, x22
	mov	w1, #3584
	mov	w2, #8
LBB9_337:
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_338:
	ldr	x20, [sp, #144]
	b	LBB9_352
LBB9_339:
	add	x20, x22, #32
	b	LBB9_341
LBB9_340:
	add	x20, x20, #56
	subs	x21, x21, #1
	b.eq	LBB9_336
LBB9_341:
	ldur	x1, [x20, #-32]
	cbz	x1, LBB9_343
	ldur	x0, [x20, #-24]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_343:
	ldur	x1, [x20, #-8]
	cmp	x1, #1
	b.lt	LBB9_340
	ldr	x0, [x20]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB9_340
LBB9_345:
Ltmp30:
LBB9_346:
	mov	x23, x0
	b	LBB9_358
LBB9_347:
Ltmp65:
	mov	x23, x0
LBB9_348:
	ldr	x20, [sp, #144]
	ldr	x24, [sp, #24]
	tbnz	w24, #0, LBB9_352
LBB9_349:
	ldr	x0, [sp, #192]
	mov	x1, x21
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_350:
	mov	x0, x22
	mov	x1, x21
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB9_352
LBB9_351:
Ltmp85:
	mov	x23, x0
LBB9_352:
	str	x20, [sp, #144]
	add	x20, x20, #8
	b	LBB9_354
LBB9_353:
	add	x20, x20, #24
	subs	x19, x19, #1
	b.eq	LBB9_311
LBB9_354:
	ldur	x1, [x20, #-8]
	cbz	x1, LBB9_353
	ldr	x0, [x20]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB9_353
LBB9_356:
Ltmp25:
	mov	x23, x0
	ldr	x1, [sp, #400]
	cbz	x1, LBB9_358
	ldr	x0, [sp, #408]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_358:
	mov	x20, #0
	b	LBB9_360
LBB9_359:
	add	x20, x20, #56
	cmp	x20, #3584
	b.eq	LBB9_336
LBB9_360:
	ldr	x1, [x22, x20]
	cbz	x1, LBB9_362
	add	x8, x22, x20
	ldr	x0, [x8, #8]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_362:
	add	x8, x22, x20
	ldr	x1, [x8, #24]
	cmp	x1, #1
	b.lt	LBB9_359
	ldr	x0, [x8, #32]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB9_359
LBB9_364:
Ltmp88:
	mov	x23, x0
	cbz	x19, LBB9_366
	mov	x0, x21
	mov	x1, x19
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB9_366:
	ldr	x8, [sp, #408]
	ldr	x9, [sp, #424]
	subs	x9, x9, x8
	b.ne	LBB9_369
LBB9_367:
	ldr	x8, [sp, #416]
	cbnz	x8, LBB9_373
LBB9_368:
	mov	x0, x23
	bl	__Unwind_Resume
LBB9_369:
	mov	x10, #-6148914691236517206
	movk	x10, #43691
	umulh	x9, x9, x10
	lsr	x19, x9, #4
	add	x20, x8, #8
	b	LBB9_371
LBB9_370:
	add	x20, x20, #24
	subs	x19, x19, #1
	b.eq	LBB9_367
LBB9_371:
	ldur	x1, [x20, #-8]
	cbz	x1, LBB9_370
	ldr	x0, [x20]
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB9_370
LBB9_373:
	ldr	x0, [sp, #400]
	add	x8, x8, x8, lsl #1
	lsl	x1, x8, #3
	mov	w2, #8
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	mov	x0, x23
	bl	__Unwind_Resume
	.loh AdrpLdr	Lloh26, Lloh27
	.loh AdrpAdrp	Lloh24, Lloh26
	.loh AdrpLdr	Lloh24, Lloh25
	.loh AdrpAdrp	Lloh22, Lloh24
	.loh AdrpLdr	Lloh22, Lloh23
	.loh AdrpAdd	Lloh20, Lloh21
	.loh AdrpLdr	Lloh18, Lloh19
	.loh AdrpLdr	Lloh16, Lloh17
	.loh AdrpAdrp	Lloh14, Lloh16
	.loh AdrpLdr	Lloh14, Lloh15
	.loh AdrpAdrp	Lloh12, Lloh14
	.loh AdrpLdr	Lloh12, Lloh13
	.loh AdrpAdrp	Lloh10, Lloh12
	.loh AdrpLdr	Lloh10, Lloh11
	.loh AdrpAdrp	Lloh8, Lloh10
	.loh AdrpLdr	Lloh8, Lloh9
	.loh AdrpLdr	Lloh6, Lloh7
	.loh AdrpAdrp	Lloh4, Lloh6
	.loh AdrpLdr	Lloh4, Lloh5
	.loh AdrpAdd	Lloh28, Lloh29
	.loh AdrpAdd	Lloh30, Lloh31
	.loh AdrpAdd	Lloh32, Lloh33
	.loh AdrpAdd	Lloh34, Lloh35
	.loh AdrpAdd	Lloh36, Lloh37
	.loh AdrpLdr	Lloh44, Lloh45
	.loh AdrpAdrp	Lloh42, Lloh44
	.loh AdrpLdr	Lloh42, Lloh43
	.loh AdrpAdrp	Lloh40, Lloh42
	.loh AdrpLdr	Lloh40, Lloh41
	.loh AdrpAdrp	Lloh38, Lloh40
	.loh AdrpLdr	Lloh38, Lloh39
	.loh AdrpAdd	Lloh52, Lloh53
	.loh AdrpLdrGot	Lloh50, Lloh51
	.loh AdrpLdrGot	Lloh48, Lloh49
	.loh AdrpAdd	Lloh46, Lloh47
	.loh AdrpAdd	Lloh58, Lloh59
	.loh AdrpAdd	Lloh56, Lloh57
	.loh AdrpAdd	Lloh54, Lloh55
	.loh AdrpAdd	Lloh64, Lloh65
	.loh AdrpAdd	Lloh62, Lloh63
	.loh AdrpAdd	Lloh60, Lloh61
	.loh AdrpAdd	Lloh72, Lloh73
	.loh AdrpAdd	Lloh70, Lloh71
	.loh AdrpLdrGot	Lloh68, Lloh69
	.loh AdrpLdrGot	Lloh66, Lloh67
	.loh AdrpAdd	Lloh74, Lloh75
	.loh AdrpAdd	Lloh78, Lloh79
	.loh AdrpAdd	Lloh76, Lloh77
	.loh AdrpAdd	Lloh80, Lloh81
	.loh AdrpAdd	Lloh84, Lloh85
	.loh AdrpLdrGot	Lloh82, Lloh83
	.loh AdrpAdd	Lloh86, Lloh87
	.loh AdrpAdd	Lloh88, Lloh89
	.loh AdrpAdd	Lloh90, Lloh91
	.loh AdrpAdd	Lloh92, Lloh93
Lfunc_end0:
	.cfi_endproc
	.section	__TEXT,__gcc_except_tab
	.p2align	2, 0x0
GCC_except_table9:
Lexception0:
	.byte	255
	.byte	255
	.byte	1
	.uleb128 Lcst_end0-Lcst_begin0
Lcst_begin0:
	.uleb128 Lfunc_begin0-Lfunc_begin0
	.uleb128 Ltmp0-Lfunc_begin0
	.byte	0
	.byte	0
	.uleb128 Ltmp0-Lfunc_begin0
	.uleb128 Ltmp1-Ltmp0
	.uleb128 Ltmp2-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp86-Lfunc_begin0
	.uleb128 Ltmp87-Ltmp86
	.uleb128 Ltmp88-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp3-Lfunc_begin0
	.uleb128 Ltmp4-Ltmp3
	.uleb128 Ltmp5-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp6-Lfunc_begin0
	.uleb128 Ltmp7-Ltmp6
	.uleb128 Ltmp8-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp41-Lfunc_begin0
	.uleb128 Ltmp42-Ltmp41
	.uleb128 Ltmp47-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp43-Lfunc_begin0
	.uleb128 Ltmp44-Ltmp43
	.uleb128 Ltmp50-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp45-Lfunc_begin0
	.uleb128 Ltmp46-Ltmp45
	.uleb128 Ltmp47-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp48-Lfunc_begin0
	.uleb128 Ltmp49-Ltmp48
	.uleb128 Ltmp50-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp49-Lfunc_begin0
	.uleb128 Ltmp54-Ltmp49
	.byte	0
	.byte	0
	.uleb128 Ltmp54-Lfunc_begin0
	.uleb128 Ltmp55-Ltmp54
	.uleb128 Ltmp56-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp57-Lfunc_begin0
	.uleb128 Ltmp58-Ltmp57
	.uleb128 Ltmp59-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp83-Lfunc_begin0
	.uleb128 Ltmp84-Ltmp83
	.uleb128 Ltmp85-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp63-Lfunc_begin0
	.uleb128 Ltmp64-Ltmp63
	.uleb128 Ltmp65-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp9-Lfunc_begin0
	.uleb128 Ltmp12-Ltmp9
	.uleb128 Ltmp13-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp18-Lfunc_begin0
	.uleb128 Ltmp19-Ltmp18
	.uleb128 Ltmp30-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp20-Lfunc_begin0
	.uleb128 Ltmp21-Ltmp20
	.uleb128 Ltmp22-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp26-Lfunc_begin0
	.uleb128 Ltmp29-Ltmp26
	.uleb128 Ltmp30-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp23-Lfunc_begin0
	.uleb128 Ltmp24-Ltmp23
	.uleb128 Ltmp25-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp16-Lfunc_begin0
	.uleb128 Ltmp17-Ltmp16
	.uleb128 Ltmp30-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp51-Lfunc_begin0
	.uleb128 Ltmp52-Ltmp51
	.uleb128 Ltmp53-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp72-Lfunc_begin0
	.uleb128 Ltmp73-Ltmp72
	.uleb128 Ltmp74-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp75-Lfunc_begin0
	.uleb128 Ltmp76-Ltmp75
	.uleb128 Ltmp77-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp37-Lfunc_begin0
	.uleb128 Ltmp38-Ltmp37
	.uleb128 Ltmp85-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp60-Lfunc_begin0
	.uleb128 Ltmp61-Ltmp60
	.uleb128 Ltmp62-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp34-Lfunc_begin0
	.uleb128 Ltmp35-Ltmp34
	.uleb128 Ltmp36-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp31-Lfunc_begin0
	.uleb128 Ltmp32-Ltmp31
	.uleb128 Ltmp33-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp81-Lfunc_begin0
	.uleb128 Ltmp82-Ltmp81
	.uleb128 Ltmp85-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp89-Lfunc_begin0
	.uleb128 Ltmp90-Ltmp89
	.uleb128 Ltmp91-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp39-Lfunc_begin0
	.uleb128 Ltmp40-Ltmp39
	.uleb128 Ltmp85-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp14-Lfunc_begin0
	.uleb128 Ltmp15-Ltmp14
	.uleb128 Ltmp30-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp78-Lfunc_begin0
	.uleb128 Ltmp79-Ltmp78
	.uleb128 Ltmp80-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp66-Lfunc_begin0
	.uleb128 Ltmp67-Ltmp66
	.uleb128 Ltmp68-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp69-Lfunc_begin0
	.uleb128 Ltmp70-Ltmp69
	.uleb128 Ltmp71-Lfunc_begin0
	.byte	0
	.uleb128 Ltmp70-Lfunc_begin0
	.uleb128 Lfunc_end0-Ltmp70
	.byte	0
	.byte	0
Lcst_end0:
	.p2align	2, 0x0

	.section	__TEXT,__text,regular,pure_instructions
	.p2align	2
__RNvCs4ke2dbba7n7_5micro8baseline:
Lfunc_begin1:
	.cfi_startproc
	.cfi_personality 155, _rust_eh_personality
	.cfi_lsda 16, Lexception1
	sub	sp, sp, #176
	.cfi_def_cfa_offset 176
	stp	x28, x27, [sp, #80]
	stp	x26, x25, [sp, #96]
	stp	x24, x23, [sp, #112]
	stp	x22, x21, [sp, #128]
	stp	x20, x19, [sp, #144]
	stp	x29, x30, [sp, #160]
	add	x29, sp, #160
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	.cfi_offset w19, -24
	.cfi_offset w20, -32
	.cfi_offset w21, -40
	.cfi_offset w22, -48
	.cfi_offset w23, -56
	.cfi_offset w24, -64
	.cfi_offset w25, -72
	.cfi_offset w26, -80
	.cfi_offset w27, -88
	.cfi_offset w28, -96
	.cfi_remember_state
	mov	x22, x3
	mov	x21, x8
	cmp	x3, x1
	ccmp	x2, #0, #4, ne
	b.ne	LBB10_3
	mov	x23, x4
	subs	x27, x1, x4
	b.hs	LBB10_5
	mov	w8, #1
	stp	x8, xzr, [x21, #16]
	stp	xzr, xzr, [x21]
	b	LBB10_4
LBB10_3:
	stp	x1, x22, [sp, #32]
Lloh94:
	adrp	x8, __RNvXsi_NtNtNtCs3bJEMBXHbwl_4core3fmt3num3impjNtB9_7Display3fmt@GOTPAGE
Lloh95:
	ldr	x8, [x8, __RNvXsi_NtNtNtCs3bJEMBXHbwl_4core3fmt3num3impjNtB9_7Display3fmt@GOTPAGEOFF]
	add	x9, sp, #32
	stp	x9, x8, [sp, #48]
	add	x9, sp, #40
	stp	x9, x8, [sp, #64]
Lloh96:
	adrp	x0, l_anon.b8f6fedf4e81f24af0c924d0260478db.19@PAGE
Lloh97:
	add	x0, x0, l_anon.b8f6fedf4e81f24af0c924d0260478db.19@PAGEOFF
	add	x8, x21, #8
	add	x1, sp, #48
	bl	__RNvNvNtCs8Hh7wWMBHrQ_5alloc3fmt6format12format_inner
	mov	w8, #1
	str	x8, [x21]
LBB10_4:
	.cfi_def_cfa wsp, 176
	ldp	x29, x30, [sp, #160]
	ldp	x20, x19, [sp, #144]
	ldp	x22, x21, [sp, #128]
	ldp	x24, x23, [sp, #112]
	ldp	x26, x25, [sp, #96]
	ldp	x28, x27, [sp, #80]
	add	sp, sp, #176
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	.cfi_restore w19
	.cfi_restore w20
	.cfi_restore w21
	.cfi_restore w22
	.cfi_restore w23
	.cfi_restore w24
	.cfi_restore w25
	.cfi_restore w26
	.cfi_restore w27
	.cfi_restore w28
	ret
LBB10_5:
	.cfi_restore_state
	adds	x20, x27, #1
	b.pl	LBB10_8
	mov	x26, #0
LBB10_7:
	mov	x0, x26
	mov	x1, x20
	bl	__RNvNtCs8Hh7wWMBHrQ_5alloc7raw_vec12handle_error
LBB10_8:
	mov	x24, x2
	mov	x25, x0
	mov	x19, x1
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	w26, #1
	mov	x0, x20
	mov	w1, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc19___rust_alloc_zeroed
	str	x0, [sp, #24]
	cbz	x0, LBB10_7
	lsl	x26, x23, #4
	and	x8, x23, #0xf000000000000000
	mov	x9, #9223372036854775800
	cmp	x26, x9
	ccmp	x8, #0, #0, ls
	b.eq	LBB10_12
	mov	x27, #0
LBB10_11:
Ltmp100:
	mov	x0, x27
	mov	x1, x26
	bl	__RNvNtCs8Hh7wWMBHrQ_5alloc7raw_vec12handle_error
Ltmp101:
	b	LBB10_44
LBB10_12:
	str	x27, [sp, #16]
	cbz	x26, LBB10_15
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	w27, #8
	mov	x0, x26
	mov	w1, #8
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	cbz	x0, LBB10_11
	mov	x27, x23
	stp	xzr, xzr, [sp, #64]
	stp	x23, x0, [sp, #48]
	cbnz	x19, LBB10_16
	b	LBB10_40
LBB10_15:
	mov	x27, #0
	mov	w0, #8
	stp	xzr, xzr, [sp, #64]
	stp	x27, x0, [sp, #48]
	cbz	x19, LBB10_40
LBB10_16:
	str	x20, [sp, #8]
	mov	x10, #0
	mov	x9, #0
	mov	x26, #0
	add	x19, x25, x19
	b	LBB10_19
LBB10_17:
	ldr	x12, [sp, #24]
	strb	w11, [x12, x8]
LBB10_18:
	mov	x26, x20
	cmp	x25, x19
	b.eq	LBB10_39
LBB10_19:
	ldrb	w8, [x25], #1
	add	x20, x26, #1
	sub	w8, w8, #65
	cmp	w8, #52
	b.hi	LBB10_38
	mov	x11, #6755502521843736
	movk	x11, #69
	movk	x11, #69, lsl #32
	lsr	x8, x11, x8
	tbz	w8, #0, LBB10_38
	cbz	x24, LBB10_24
	cmp	x26, x22
	b.hs	LBB10_42
	ldrb	w8, [x24, x26]
	subs	w8, w8, #33
	csel	w8, wzr, w8, lo
	cmp	w8, #60
	mov	w11, #60
	csel	w28, w8, w11, lo
	cbnz	x9, LBB10_25
	b	LBB10_28
LBB10_24:
	mov	w28, #40
	cbz	x9, LBB10_28
LBB10_25:
	add	x8, x9, x10
	add	x8, x0, x8, lsl #4
	sub	x8, x8, #8
	sub	x11, x10, #1
LBB10_26:
	add	x12, x11, x9
	cmp	x12, x27
	csel	x12, xzr, x27, lo
	sub	x12, x8, x12, lsl #4
	ldrb	w12, [x12]
	cmp	w12, w28, uxtb
	b.lo	LBB10_28
	sub	x8, x8, #16
	sub	x9, x9, #1
	cbnz	x9, LBB10_26
LBB10_28:
	str	x9, [sp, #72]
	cmp	x9, x27
	b.ne	LBB10_31
Ltmp94:
	add	x0, sp, #48
	bl	__RNvMs4_NtNtCs8Hh7wWMBHrQ_5alloc11collections9vec_dequeINtB5_8VecDequeTjhEE4growCs4ke2dbba7n7_5micro
Ltmp95:
	ldp	x10, x9, [sp, #64]
	ldp	x27, x0, [sp, #48]
LBB10_31:
	add	x10, x10, x9
	cmp	x10, x27
	csel	x11, xzr, x27, lo
	subs	x8, x20, x23
	csel	x8, xzr, x8, lo
	add	x9, x9, #1
	str	x9, [sp, #72]
	sub	x10, x10, x11
	add	x10, x0, x10, lsl #4
	str	x26, [x10]
	strb	w28, [x10, #8]
	ldr	x10, [sp, #64]
	cbz	x9, LBB10_34
LBB10_32:
	cmp	x10, x27
	csel	x11, xzr, x27, lo
	sub	x11, x10, x11
	lsl	x11, x11, #4
	ldr	x11, [x0, x11]
	cmp	x11, x8
	b.hs	LBB10_36
	add	x10, x10, #1
	cmp	x10, x27
	csel	x11, xzr, x27, lo
	sub	x10, x10, x11
	subs	x9, x9, #1
	b.ne	LBB10_32
LBB10_34:
	mov	x9, #0
	stp	x10, xzr, [sp, #64]
	cmp	x20, x23
	b.lo	LBB10_18
	mov	w11, #0
	ldr	x12, [sp, #16]
	cmp	x8, x12
	b.ls	LBB10_17
	b	LBB10_43
LBB10_36:
	stp	x10, x9, [sp, #64]
	cmp	x20, x23
	b.lo	LBB10_18
	cmp	x10, x27
	csel	x11, xzr, x27, lo
	sub	x11, x10, x11
	add	x11, x0, x11, lsl #4
	ldrb	w11, [x11, #8]
	ldr	x12, [sp, #16]
	cmp	x8, x12
	b.ls	LBB10_17
	b	LBB10_43
LBB10_38:
	mov	x10, #0
	mov	x9, #0
	add	x8, sp, #48
	stp	xzr, xzr, [x8, #16]
	b	LBB10_18
LBB10_39:
	ldr	x27, [sp, #48]
	ldr	x20, [sp, #8]
LBB10_40:
	ldr	x8, [sp, #24]
	stp	x8, x20, [x21, #16]
	stp	xzr, x20, [x21]
	cbz	x27, LBB10_4
	ldr	x0, [sp, #56]
	lsl	x1, x27, #4
	mov	w2, #8
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB10_4
LBB10_42:
Ltmp92:
Lloh98:
	adrp	x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.20@PAGE
Lloh99:
	add	x2, x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.20@PAGEOFF
	mov	x0, x26
	mov	x1, x22
	bl	__RNvNtCs3bJEMBXHbwl_4core9panicking18panic_bounds_check
Ltmp93:
	b	LBB10_44
LBB10_43:
Ltmp97:
Lloh100:
	adrp	x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.21@PAGE
Lloh101:
	add	x2, x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.21@PAGEOFF
	mov	x0, x8
	ldr	x1, [sp, #8]
	bl	__RNvNtCs3bJEMBXHbwl_4core9panicking18panic_bounds_check
Ltmp98:
LBB10_44:
	brk	#0x1
LBB10_45:
Ltmp96:
	mov	x21, x0
	ldr	x27, [sp, #48]
	b	LBB10_47
LBB10_46:
Ltmp99:
	mov	x21, x0
LBB10_47:
	cbz	x27, LBB10_49
	ldr	x0, [sp, #56]
	lsl	x1, x27, #4
	mov	w2, #8
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB10_49:
	ldr	x20, [sp, #8]
	ldr	x0, [sp, #24]
	mov	x1, x20
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	mov	x0, x21
	bl	__Unwind_Resume
LBB10_50:
Ltmp102:
	mov	x21, x0
	ldr	x0, [sp, #24]
	mov	x1, x20
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	mov	x0, x21
	bl	__Unwind_Resume
	.loh AdrpAdd	Lloh96, Lloh97
	.loh AdrpLdrGot	Lloh94, Lloh95
	.loh AdrpAdd	Lloh98, Lloh99
	.loh AdrpAdd	Lloh100, Lloh101
Lfunc_end1:
	.cfi_endproc
	.section	__TEXT,__gcc_except_tab
	.p2align	2, 0x0
GCC_except_table10:
Lexception1:
	.byte	255
	.byte	255
	.byte	1
	.uleb128 Lcst_end1-Lcst_begin1
Lcst_begin1:
	.uleb128 Lfunc_begin1-Lfunc_begin1
	.uleb128 Ltmp100-Lfunc_begin1
	.byte	0
	.byte	0
	.uleb128 Ltmp100-Lfunc_begin1
	.uleb128 Ltmp101-Ltmp100
	.uleb128 Ltmp102-Lfunc_begin1
	.byte	0
	.uleb128 Ltmp94-Lfunc_begin1
	.uleb128 Ltmp95-Ltmp94
	.uleb128 Ltmp96-Lfunc_begin1
	.byte	0
	.uleb128 Ltmp92-Lfunc_begin1
	.uleb128 Ltmp98-Ltmp92
	.uleb128 Ltmp99-Lfunc_begin1
	.byte	0
	.uleb128 Ltmp98-Lfunc_begin1
	.uleb128 Lfunc_end1-Ltmp98
	.byte	0
	.byte	0
Lcst_end1:
	.p2align	2, 0x0

	.section	__TEXT,__text,regular,pure_instructions
	.p2align	2
__RNvCs4ke2dbba7n7_5micro9candidate:
Lfunc_begin2:
	.cfi_startproc
	.cfi_personality 155, _rust_eh_personality
	.cfi_lsda 16, Lexception2
	stp	x28, x27, [sp, #-96]!
	.cfi_def_cfa_offset 96
	stp	x26, x25, [sp, #16]
	stp	x24, x23, [sp, #32]
	stp	x22, x21, [sp, #48]
	stp	x20, x19, [sp, #64]
	stp	x29, x30, [sp, #80]
	add	x29, sp, #80
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	.cfi_offset w19, -24
	.cfi_offset w20, -32
	.cfi_offset w21, -40
	.cfi_offset w22, -48
	.cfi_offset w23, -56
	.cfi_offset w24, -64
	.cfi_offset w25, -72
	.cfi_offset w26, -80
	.cfi_offset w27, -88
	.cfi_offset w28, -96
	.cfi_remember_state
	sub	sp, sp, #656
	mov	x22, x3
	mov	x21, x8
	cmp	x3, x1
	ccmp	x2, #0, #4, ne
	b.ne	LBB11_3
	mov	x23, x4
	subs	x28, x1, x4
	b.hs	LBB11_5
	mov	w8, #1
	stp	x8, xzr, [x21, #16]
	stp	xzr, xzr, [x21]
	b	LBB11_4
LBB11_3:
	stp	x1, x22, [sp, #32]
Lloh102:
	adrp	x8, __RNvXsi_NtNtNtCs3bJEMBXHbwl_4core3fmt3num3impjNtB9_7Display3fmt@GOTPAGE
Lloh103:
	ldr	x8, [x8, __RNvXsi_NtNtNtCs3bJEMBXHbwl_4core3fmt3num3impjNtB9_7Display3fmt@GOTPAGEOFF]
	add	x9, sp, #32
	stp	x9, x8, [sp, #48]
	add	x9, sp, #40
	stp	x9, x8, [sp, #64]
Lloh104:
	adrp	x0, l_anon.b8f6fedf4e81f24af0c924d0260478db.19@PAGE
Lloh105:
	add	x0, x0, l_anon.b8f6fedf4e81f24af0c924d0260478db.19@PAGEOFF
	add	x8, x21, #8
	add	x1, sp, #48
	bl	__RNvNvNtCs8Hh7wWMBHrQ_5alloc3fmt6format12format_inner
	mov	w8, #1
	str	x8, [x21]
LBB11_4:
	add	sp, sp, #656
	.cfi_def_cfa wsp, 96
	ldp	x29, x30, [sp, #80]
	ldp	x20, x19, [sp, #64]
	ldp	x22, x21, [sp, #48]
	ldp	x24, x23, [sp, #32]
	ldp	x26, x25, [sp, #16]
	ldp	x28, x27, [sp], #96
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	.cfi_restore w19
	.cfi_restore w20
	.cfi_restore w21
	.cfi_restore w22
	.cfi_restore w23
	.cfi_restore w24
	.cfi_restore w25
	.cfi_restore w26
	.cfi_restore w27
	.cfi_restore w28
	ret
LBB11_5:
	.cfi_restore_state
	adds	x20, x28, #1
	b.pl	LBB11_8
	mov	x26, #0
LBB11_7:
	mov	x0, x26
	mov	x1, x20
	bl	__RNvNtCs8Hh7wWMBHrQ_5alloc7raw_vec12handle_error
LBB11_8:
	mov	x24, x2
	mov	x25, x0
	mov	x19, x1
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	w26, #1
	mov	x0, x20
	mov	w1, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc19___rust_alloc_zeroed
	str	x0, [sp, #24]
	cbz	x0, LBB11_7
	sub	x8, x23, #1
	cmp	x8, #63
	mov	x8, x19
	b.hs	LBB11_34
	movi.2d	v0, #0000000000000000
	stp	q0, q0, [sp, #528]
	stp	q0, q0, [sp, #496]
	stp	q0, q0, [sp, #464]
	stp	q0, q0, [sp, #432]
	stp	q0, q0, [sp, #400]
	stp	q0, q0, [sp, #368]
	stp	q0, q0, [sp, #336]
	stp	q0, q0, [sp, #304]
	stp	q0, q0, [sp, #272]
	stp	q0, q0, [sp, #240]
	stp	q0, q0, [sp, #208]
	stp	q0, q0, [sp, #176]
	stp	q0, q0, [sp, #144]
	stp	q0, q0, [sp, #112]
	stp	q0, q0, [sp, #80]
	stp	q0, q0, [sp, #48]
	stp	q0, q0, [sp, #608]
	stp	q0, q0, [sp, #576]
	str	q0, [sp, #560]
	cbz	x8, LBB11_37
	mov	x0, #0
	mov	x1, #0
	mov	x9, #0
	add	x10, sp, #48
	add	x11, x10, #512
	add	x12, x10, #576
	add	x13, x25, x8
Lloh106:
	adrp	x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.26@PAGE
Lloh107:
	add	x2, x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.26@PAGEOFF
Lloh108:
	adrp	x14, l_anon.b8f6fedf4e81f24af0c924d0260478db.27@PAGE
Lloh109:
	add	x14, x14, l_anon.b8f6fedf4e81f24af0c924d0260478db.27@PAGEOFF
	mov	x16, #6755502521843736
	movk	x16, #69
	movk	x16, #69, lsl #32
Lloh110:
	adrp	x15, l_anon.b8f6fedf4e81f24af0c924d0260478db.25@PAGE
Lloh111:
	add	x15, x15, l_anon.b8f6fedf4e81f24af0c924d0260478db.25@PAGEOFF
	mov	w17, #60
Lloh112:
	adrp	x8, l_anon.b8f6fedf4e81f24af0c924d0260478db.24@PAGE
Lloh113:
	add	x8, x8, l_anon.b8f6fedf4e81f24af0c924d0260478db.24@PAGEOFF
	b	LBB11_14
LBB11_12:
	mov	x0, #0
	mov	x1, #0
	stp	xzr, xzr, [x12]
LBB11_13:
	mov	x9, x3
	cmp	x25, x13
	b.eq	LBB11_37
LBB11_14:
	ldrb	w4, [x25], #1
	add	x3, x9, #1
	sub	w4, w4, #65
	cmp	w4, #52
	b.hi	LBB11_12
	lsr	x4, x16, x4
	tbz	w4, #0, LBB11_12
	cbz	x24, LBB11_19
	cmp	x9, x22
	b.hs	LBB11_71
	ldrb	w4, [x24, x9]
	subs	w4, w4, #33
	csel	w4, wzr, w4, lo
	cmp	w4, #60
	csel	w5, w4, w17, lo
	subs	x4, x3, x23
	csel	x4, xzr, x4, lo
	cmp	x0, x1
	b.ne	LBB11_20
	b	LBB11_29
LBB11_19:
	mov	w5, #40
	subs	x4, x3, x23
	csel	x4, xzr, x4, lo
	cmp	x0, x1
	b.eq	LBB11_29
LBB11_20:
	ldr	x6, [x10, x0, lsl #3]
	cmp	x6, x4
	b.hs	LBB11_22
	add	w0, w0, #1
	and	x0, x0, #0x3f
	str	x0, [sp, #624]
	cmp	x0, x1
	b.ne	LBB11_20
	b	LBB11_28
LBB11_22:
	cmp	x0, x1
	b.eq	LBB11_28
	sub	w6, w1, #1
	and	x6, x6, #0x3f
	ldrb	w7, [x11, x6]
	cmp	w7, w5, uxtb
	b.lo	LBB11_27
LBB11_24:
	cmp	x0, x6
	b.eq	LBB11_26
	mov	x1, x6
	sub	w6, w1, #1
	and	x6, x6, #0x3f
	ldrb	w7, [x11, x6]
	cmp	w7, w5, uxtb
	b.hs	LBB11_24
	b	LBB11_27
LBB11_26:
	mov	x1, x0
LBB11_27:
	str	x1, [sp, #632]
LBB11_28:
	mov	x0, x1
LBB11_29:
	str	x9, [x10, x0, lsl #3]
	ldr	x0, [sp, #632]
	cmp	x0, #63
	b.hi	LBB11_70
	strb	w5, [x11, x0]
	ldr	w9, [sp, #632]
	add	w9, w9, #1
	and	x1, x9, #0x3f
	str	x1, [sp, #632]
	ldr	x0, [sp, #624]
	cmp	x0, #64
	b.hs	LBB11_69
	cmp	x3, x23
	b.lo	LBB11_13
	cmp	x4, x28
	b.hi	LBB11_72
	ldrb	w9, [x11, x0]
	ldr	x5, [sp, #24]
	strb	w9, [x5, x4]
	b	LBB11_13
LBB11_34:
	lsl	x26, x23, #4
	and	x9, x23, #0xf000000000000000
	mov	x10, #9223372036854775800
	cmp	x26, x10
	ccmp	x9, #0, #0, ls
	b.eq	LBB11_38
	mov	x27, #0
LBB11_36:
Ltmp111:
	mov	x0, x27
	mov	x1, x26
	bl	__RNvNtCs8Hh7wWMBHrQ_5alloc7raw_vec12handle_error
Ltmp112:
	b	LBB11_76
LBB11_37:
	ldr	x8, [sp, #24]
	stp	x8, x20, [x21, #16]
	stp	xzr, x20, [x21]
	b	LBB11_4
LBB11_38:
	str	x20, [sp, #8]
	cbz	x26, LBB11_41
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	w27, #8
	mov	x0, x26
	mov	w1, #8
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	cbz	x0, LBB11_36
	mov	x27, x23
	mov	x8, x19
	b	LBB11_42
LBB11_41:
	mov	x27, #0
	mov	w0, #8
LBB11_42:
	stp	xzr, xzr, [sp, #64]
	stp	x27, x0, [sp, #48]
	cbz	x8, LBB11_67
	mov	x10, #0
	mov	x9, #0
	mov	x26, #0
	add	x8, x25, x8
	str	x8, [sp, #16]
	b	LBB11_46
LBB11_44:
	ldr	x12, [sp, #24]
	strb	w11, [x12, x8]
LBB11_45:
	mov	x26, x20
	ldr	x8, [sp, #16]
	cmp	x25, x8
	b.eq	LBB11_66
LBB11_46:
	ldrb	w8, [x25], #1
	add	x20, x26, #1
	sub	w8, w8, #65
	cmp	w8, #52
	b.hi	LBB11_65
	mov	x11, #6755502521843736
	movk	x11, #69
	movk	x11, #69, lsl #32
	lsr	x8, x11, x8
	tbz	w8, #0, LBB11_65
	cbz	x24, LBB11_51
	cmp	x26, x22
	b.hs	LBB11_74
	ldrb	w8, [x24, x26]
	subs	w8, w8, #33
	csel	w8, wzr, w8, lo
	cmp	w8, #60
	mov	w11, #60
	csel	w19, w8, w11, lo
	cbnz	x9, LBB11_52
	b	LBB11_55
LBB11_51:
	mov	w19, #40
	cbz	x9, LBB11_55
LBB11_52:
	add	x8, x9, x10
	add	x8, x0, x8, lsl #4
	sub	x8, x8, #8
	sub	x11, x10, #1
LBB11_53:
	add	x12, x11, x9
	cmp	x12, x27
	csel	x12, xzr, x27, lo
	sub	x12, x8, x12, lsl #4
	ldrb	w12, [x12]
	cmp	w12, w19, uxtb
	b.lo	LBB11_55
	sub	x8, x8, #16
	sub	x9, x9, #1
	cbnz	x9, LBB11_53
LBB11_55:
	str	x9, [sp, #72]
	cmp	x9, x27
	b.ne	LBB11_58
Ltmp105:
	add	x0, sp, #48
	bl	__RNvMs4_NtNtCs8Hh7wWMBHrQ_5alloc11collections9vec_dequeINtB5_8VecDequeTjhEE4growCs4ke2dbba7n7_5micro
Ltmp106:
	ldp	x10, x9, [sp, #64]
	ldp	x27, x0, [sp, #48]
LBB11_58:
	add	x10, x10, x9
	cmp	x10, x27
	csel	x11, xzr, x27, lo
	subs	x8, x20, x23
	csel	x8, xzr, x8, lo
	add	x9, x9, #1
	str	x9, [sp, #72]
	sub	x10, x10, x11
	add	x10, x0, x10, lsl #4
	str	x26, [x10]
	strb	w19, [x10, #8]
	ldr	x10, [sp, #64]
	cbz	x9, LBB11_61
LBB11_59:
	cmp	x10, x27
	csel	x11, xzr, x27, lo
	sub	x11, x10, x11
	lsl	x11, x11, #4
	ldr	x11, [x0, x11]
	cmp	x11, x8
	b.hs	LBB11_63
	add	x10, x10, #1
	cmp	x10, x27
	csel	x11, xzr, x27, lo
	sub	x10, x10, x11
	subs	x9, x9, #1
	b.ne	LBB11_59
LBB11_61:
	mov	x9, #0
	stp	x10, xzr, [sp, #64]
	cmp	x20, x23
	b.lo	LBB11_45
	mov	w11, #0
	cmp	x8, x28
	b.ls	LBB11_44
	b	LBB11_75
LBB11_63:
	stp	x10, x9, [sp, #64]
	cmp	x20, x23
	b.lo	LBB11_45
	cmp	x10, x27
	csel	x11, xzr, x27, lo
	sub	x11, x10, x11
	add	x11, x0, x11, lsl #4
	ldrb	w11, [x11, #8]
	cmp	x8, x28
	b.ls	LBB11_44
	b	LBB11_75
LBB11_65:
	mov	x10, #0
	mov	x9, #0
	add	x8, sp, #48
	stp	xzr, xzr, [x8, #16]
	b	LBB11_45
LBB11_66:
	ldr	x27, [sp, #48]
LBB11_67:
	ldr	x9, [sp, #24]
	ldr	x8, [sp, #8]
	stp	x9, x8, [x21, #16]
	stp	xzr, x8, [x21]
	cbz	x27, LBB11_4
	ldr	x0, [sp, #56]
	lsl	x1, x27, #4
	mov	w2, #8
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	b	LBB11_4
LBB11_69:
	mov	x2, x14
LBB11_70:
Ltmp113:
	mov	w1, #64
	bl	__RNvNtCs3bJEMBXHbwl_4core9panicking18panic_bounds_check
Ltmp114:
	b	LBB11_76
LBB11_71:
	mov	x10, x20
	b	LBB11_73
LBB11_72:
	mov	x9, x4
	mov	x10, x20
	mov	x22, x20
	mov	x8, x15
LBB11_73:
Ltmp115:
	mov	x0, x9
	mov	x1, x22
	mov	x2, x8
	mov	x20, x10
	bl	__RNvNtCs3bJEMBXHbwl_4core9panicking18panic_bounds_check
Ltmp116:
	b	LBB11_76
LBB11_74:
Ltmp103:
Lloh114:
	adrp	x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.22@PAGE
Lloh115:
	add	x2, x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.22@PAGEOFF
	mov	x0, x26
	mov	x1, x22
	bl	__RNvNtCs3bJEMBXHbwl_4core9panicking18panic_bounds_check
Ltmp104:
	b	LBB11_76
LBB11_75:
Ltmp108:
Lloh116:
	adrp	x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.23@PAGE
Lloh117:
	add	x2, x2, l_anon.b8f6fedf4e81f24af0c924d0260478db.23@PAGEOFF
	mov	x0, x8
	ldr	x1, [sp, #8]
	bl	__RNvNtCs3bJEMBXHbwl_4core9panicking18panic_bounds_check
Ltmp109:
LBB11_76:
	brk	#0x1
LBB11_77:
Ltmp107:
	mov	x21, x0
	ldr	x27, [sp, #48]
	b	LBB11_79
LBB11_78:
Ltmp110:
	mov	x21, x0
LBB11_79:
	cbz	x27, LBB11_81
	ldr	x0, [sp, #56]
	lsl	x1, x27, #4
	mov	w2, #8
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
LBB11_81:
	ldr	x20, [sp, #8]
	ldr	x0, [sp, #24]
	mov	x1, x20
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	mov	x0, x21
	bl	__Unwind_Resume
LBB11_82:
Ltmp117:
	mov	x21, x0
	ldr	x0, [sp, #24]
	mov	x1, x20
	mov	w2, #1
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_dealloc
	mov	x0, x21
	bl	__Unwind_Resume
	.loh AdrpAdd	Lloh104, Lloh105
	.loh AdrpLdrGot	Lloh102, Lloh103
	.loh AdrpAdd	Lloh112, Lloh113
	.loh AdrpAdd	Lloh110, Lloh111
	.loh AdrpAdd	Lloh108, Lloh109
	.loh AdrpAdd	Lloh106, Lloh107
	.loh AdrpAdd	Lloh114, Lloh115
	.loh AdrpAdd	Lloh116, Lloh117
Lfunc_end2:
	.cfi_endproc
	.section	__TEXT,__gcc_except_tab
	.p2align	2, 0x0
GCC_except_table11:
Lexception2:
	.byte	255
	.byte	255
	.byte	1
	.uleb128 Lcst_end2-Lcst_begin2
Lcst_begin2:
	.uleb128 Lfunc_begin2-Lfunc_begin2
	.uleb128 Ltmp111-Lfunc_begin2
	.byte	0
	.byte	0
	.uleb128 Ltmp111-Lfunc_begin2
	.uleb128 Ltmp112-Ltmp111
	.uleb128 Ltmp117-Lfunc_begin2
	.byte	0
	.uleb128 Ltmp105-Lfunc_begin2
	.uleb128 Ltmp106-Ltmp105
	.uleb128 Ltmp107-Lfunc_begin2
	.byte	0
	.uleb128 Ltmp113-Lfunc_begin2
	.uleb128 Ltmp116-Ltmp113
	.uleb128 Ltmp117-Lfunc_begin2
	.byte	0
	.uleb128 Ltmp103-Lfunc_begin2
	.uleb128 Ltmp109-Ltmp103
	.uleb128 Ltmp110-Lfunc_begin2
	.byte	0
	.uleb128 Ltmp109-Lfunc_begin2
	.uleb128 Lfunc_end2-Ltmp109
	.byte	0
	.byte	0
Lcst_end2:
	.p2align	2, 0x0

	.section	__TEXT,__text,regular,pure_instructions
	.p2align	2
__RNvMs4_NtCs8Hh7wWMBHrQ_5alloc7raw_vecINtB5_6RawVecTjhEE8grow_oneCs4ke2dbba7n7_5micro:
	.cfi_startproc
	sub	sp, sp, #64
	.cfi_def_cfa_offset 64
	stp	x20, x19, [sp, #32]
	stp	x29, x30, [sp, #48]
	add	x29, sp, #48
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	.cfi_offset w19, -24
	.cfi_offset w20, -32
	.cfi_remember_state
	mov	x19, x0
	ldp	x1, x2, [x0]
	lsl	x8, x1, #1
	mov	w9, #4
	cmp	x8, #4
	csel	x20, x8, x9, hi
	add	x0, sp, #8
	mov	x3, x20
	mov	w4, #8
	mov	w5, #16
	bl	__RNvMs5_NtCs8Hh7wWMBHrQ_5alloc7raw_vecNtB5_11RawVecInner11finish_growCs4ke2dbba7n7_5micro
	ldr	x8, [sp, #8]
	cbnz	x8, LBB12_2
	ldr	x8, [sp, #16]
	stp	x20, x8, [x19]
	.cfi_def_cfa wsp, 64
	ldp	x29, x30, [sp, #48]
	ldp	x20, x19, [sp, #32]
	add	sp, sp, #64
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	.cfi_restore w19
	.cfi_restore w20
	ret
LBB12_2:
	.cfi_restore_state
	ldp	x0, x1, [sp, #16]
	bl	__RNvNtCs8Hh7wWMBHrQ_5alloc7raw_vec12handle_error
	.cfi_endproc

	.p2align	2
__RNvMs4_NtNtCs8Hh7wWMBHrQ_5alloc11collections9vec_dequeINtB5_8VecDequeTjhEE4growCs4ke2dbba7n7_5micro:
	.cfi_startproc
	stp	x20, x19, [sp, #-32]!
	.cfi_def_cfa_offset 32
	stp	x29, x30, [sp, #16]
	add	x29, sp, #16
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	.cfi_offset w19, -24
	.cfi_offset w20, -32
	.cfi_remember_state
	mov	x19, x0
	ldr	x20, [x0]
	bl	__RNvMs4_NtCs8Hh7wWMBHrQ_5alloc7raw_vecINtB5_6RawVecTjhEE8grow_oneCs4ke2dbba7n7_5micro
	ldp	x8, x9, [x19, #16]
	sub	x10, x20, x9
	cmp	x8, x10
	b.ls	LBB13_3
	ldr	x11, [x19]
	sub	x10, x20, x8
	sub	x9, x9, x10
	sub	x12, x11, x20
	cmp	x12, x9
	ccmp	x10, x9, #0, hs
	b.hi	LBB13_4
	sub	x20, x11, x10
	ldr	x9, [x19, #8]
	add	x1, x9, x8, lsl #4
	add	x0, x9, x20, lsl #4
	lsl	x2, x10, #4
	bl	_memmove
	str	x20, [x19, #16]
LBB13_3:
	.cfi_def_cfa wsp, 32
	ldp	x29, x30, [sp, #16]
	ldp	x20, x19, [sp], #32
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	.cfi_restore w19
	.cfi_restore w20
	ret
LBB13_4:
	.cfi_restore_state
	ldr	x1, [x19, #8]
	add	x0, x1, x20, lsl #4
	lsl	x2, x9, #4
	.cfi_def_cfa wsp, 32
	ldp	x29, x30, [sp, #16]
	ldp	x20, x19, [sp], #32
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	.cfi_restore w19
	.cfi_restore w20
	b	_memcpy
	.cfi_endproc

	.p2align	2
__RNvMs5_NtCs8Hh7wWMBHrQ_5alloc7raw_vecNtB5_11RawVecInner11finish_growCs4ke2dbba7n7_5micro:
	.cfi_startproc
	stp	x22, x21, [sp, #-48]!
	.cfi_def_cfa_offset 48
	stp	x20, x19, [sp, #16]
	stp	x29, x30, [sp, #32]
	add	x29, sp, #32
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	.cfi_offset w19, -24
	.cfi_offset w20, -32
	.cfi_offset w21, -40
	.cfi_offset w22, -48
	mov	x19, x0
	mul	x20, x5, x3
	umulh	x8, x5, x3
	mov	x9, #-9223372036854775808
	sub	x9, x9, x4
	cmp	xzr, x8
	ccmp	x20, x9, #2, eq
	b.ls	LBB14_2
	mov	x20, #0
	mov	w8, #1
	mov	w9, #8
	b	LBB14_10
LBB14_2:
	mov	x21, x4
	cbz	x1, LBB14_4
	mul	x1, x5, x1
	mov	x0, x2
	mov	x2, x21
	mov	x3, x20
	bl	__RNvCs5fGHjzWXRav_7___rustc14___rust_realloc
	cbnz	x0, LBB14_8
	b	LBB14_6
LBB14_4:
	cbz	x20, LBB14_7
	bl	__RNvCs5fGHjzWXRav_7___rustc35___rust_no_alloc_shim_is_unstable_v2
	mov	x0, x20
	mov	x1, x21
	bl	__RNvCs5fGHjzWXRav_7___rustc12___rust_alloc
	cbnz	x0, LBB14_8
LBB14_6:
	str	x21, [x19, #8]
	mov	w8, #1
	b	LBB14_9
LBB14_7:
	mov	x0, x21
LBB14_8:
	mov	x8, #0
	str	x0, [x19, #8]
LBB14_9:
	mov	w9, #16
LBB14_10:
	str	x20, [x19, x9]
	str	x8, [x19]
	.cfi_def_cfa wsp, 48
	ldp	x29, x30, [sp, #32]
	ldp	x20, x19, [sp, #16]
	ldp	x22, x21, [sp], #48
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	.cfi_restore w19
	.cfi_restore w20
	.cfi_restore w21
	.cfi_restore w22
	ret
	.cfi_endproc

	.p2align	2
__RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRINtNtB8_6result6ResultINtNtCs8Hh7wWMBHrQ_5alloc3vec3VechENtNtBX_6string6StringENtB6_5Debug3fmtCs4ke2dbba7n7_5micro:
	.cfi_startproc
	sub	sp, sp, #32
	.cfi_def_cfa_offset 32
	stp	x29, x30, [sp, #16]
	add	x29, sp, #16
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	mov	x8, x1
	ldr	x9, [x0]
	ldr	x10, [x9], #8
	cbz	x10, LBB15_2
	str	x9, [sp, #8]
Lloh118:
	adrp	x1, l_anon.b8f6fedf4e81f24af0c924d0260478db.43@PAGE
Lloh119:
	add	x1, x1, l_anon.b8f6fedf4e81f24af0c924d0260478db.43@PAGEOFF
Lloh120:
	adrp	x4, l_anon.b8f6fedf4e81f24af0c924d0260478db.42@PAGE
Lloh121:
	add	x4, x4, l_anon.b8f6fedf4e81f24af0c924d0260478db.42@PAGEOFF
	add	x3, sp, #8
	mov	x0, x8
	mov	w2, #3
	b	LBB15_3
LBB15_2:
	str	x9, [sp, #8]
Lloh122:
	adrp	x1, l_anon.b8f6fedf4e81f24af0c924d0260478db.41@PAGE
Lloh123:
	add	x1, x1, l_anon.b8f6fedf4e81f24af0c924d0260478db.41@PAGEOFF
Lloh124:
	adrp	x4, l_anon.b8f6fedf4e81f24af0c924d0260478db.40@PAGE
Lloh125:
	add	x4, x4, l_anon.b8f6fedf4e81f24af0c924d0260478db.40@PAGEOFF
	add	x3, sp, #8
	mov	x0, x8
	mov	w2, #2
LBB15_3:
	bl	__RNvMsa_NtCs3bJEMBXHbwl_4core3fmtNtB5_9Formatter25debug_tuple_field1_finish
	.cfi_def_cfa wsp, 32
	ldp	x29, x30, [sp, #16]
	add	sp, sp, #32
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	ret
	.loh AdrpAdd	Lloh120, Lloh121
	.loh AdrpAdd	Lloh118, Lloh119
	.loh AdrpAdd	Lloh124, Lloh125
	.loh AdrpAdd	Lloh122, Lloh123
	.cfi_endproc

	.p2align	2
__RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRINtNtCs8Hh7wWMBHrQ_5alloc3vec3VechENtB6_5Debug3fmtCs4ke2dbba7n7_5micro:
	.cfi_startproc
	sub	sp, sp, #80
	.cfi_def_cfa_offset 80
	stp	x22, x21, [sp, #32]
	stp	x20, x19, [sp, #48]
	stp	x29, x30, [sp, #64]
	add	x29, sp, #64
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	.cfi_offset w19, -24
	.cfi_offset w20, -32
	.cfi_offset w21, -40
	.cfi_offset w22, -48
	ldr	x8, [x0]
	ldp	x21, x20, [x8, #8]
	add	x8, sp, #8
	mov	x0, x1
	bl	__RNvMsa_NtCs3bJEMBXHbwl_4core3fmtNtB5_9Formatter10debug_list
	cbz	x20, LBB16_3
Lloh126:
	adrp	x19, l_anon.b8f6fedf4e81f24af0c924d0260478db.0@PAGE
Lloh127:
	add	x19, x19, l_anon.b8f6fedf4e81f24af0c924d0260478db.0@PAGEOFF
LBB16_2:
	str	x21, [sp, #24]
	add	x21, x21, #1
	add	x0, sp, #8
	add	x1, sp, #24
	mov	x2, x19
	bl	__RNvMs6_NtNtCs3bJEMBXHbwl_4core3fmt8buildersNtB5_9DebugList5entry
	subs	x20, x20, #1
	b.ne	LBB16_2
LBB16_3:
	add	x0, sp, #8
	bl	__RNvMs6_NtNtCs3bJEMBXHbwl_4core3fmt8buildersNtB5_9DebugList6finish
	.cfi_def_cfa wsp, 80
	ldp	x29, x30, [sp, #64]
	ldp	x20, x19, [sp, #48]
	ldp	x22, x21, [sp, #32]
	add	sp, sp, #80
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	.cfi_restore w19
	.cfi_restore w20
	.cfi_restore w21
	.cfi_restore w22
	ret
	.loh AdrpAdd	Lloh126, Lloh127
	.cfi_endproc

	.p2align	2
__RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRNtNtCs8Hh7wWMBHrQ_5alloc6string6StringNtB6_5Debug3fmtCs4ke2dbba7n7_5micro:
	.cfi_startproc
	mov	x2, x1
	ldr	x8, [x0]
	ldp	x0, x1, [x8, #8]
	b	__RNvXsh_NtCs3bJEMBXHbwl_4core3fmteNtB5_5Debug3fmt
	.cfi_endproc

	.p2align	2
__RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRNtNtNtB8_3num5error12IntErrorKindNtB6_5Debug3fmtCs4ke2dbba7n7_5micro:
	.cfi_startproc
	mov	x8, x1
	ldr	x9, [x0]
	ldrb	w9, [x9]
Lloh128:
	adrp	x10, l_switch.table._RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRNtNtNtB8_3num5error12IntErrorKindNtB6_5Debug3fmtCs4ke2dbba7n7_5micro@PAGE
Lloh129:
	add	x10, x10, l_switch.table._RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRNtNtNtB8_3num5error12IntErrorKindNtB6_5Debug3fmtCs4ke2dbba7n7_5micro@PAGEOFF
	ldrb	w2, [x10, x9]
Lloh130:
	adrp	x10, l_switch.table._RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRNtNtNtB8_3num5error12IntErrorKindNtB6_5Debug3fmtCs4ke2dbba7n7_5micro.87@PAGE
Lloh131:
	add	x10, x10, l_switch.table._RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRNtNtNtB8_3num5error12IntErrorKindNtB6_5Debug3fmtCs4ke2dbba7n7_5micro.87@PAGEOFF
	ldr	x1, [x10, x9, lsl #3]
	mov	x0, x8
	b	__RNvMsa_NtCs3bJEMBXHbwl_4core3fmtNtB5_9Formatter9write_str
	.loh AdrpAdd	Lloh130, Lloh131
	.loh AdrpAdd	Lloh128, Lloh129
	.cfi_endproc

	.p2align	2
__RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRhNtB6_5Debug3fmtCs4ke2dbba7n7_5micro:
	.cfi_startproc
	ldr	x0, [x0]
	ldr	w8, [x1, #16]
	tbnz	w8, #25, LBB19_3
	tbnz	w8, #26, LBB19_4
	b	__RNvXNtNtNtCs3bJEMBXHbwl_4core3fmt3num3imphNtB6_7Display3fmt
LBB19_3:
	b	__RNvXse_NtNtCs3bJEMBXHbwl_4core3fmt3numhNtB7_8LowerHex3fmt
LBB19_4:
	b	__RNvXsg_NtNtCs3bJEMBXHbwl_4core3fmt3numhNtB7_8UpperHex3fmt
	.cfi_endproc

	.p2align	2
__RNvXsd_NtNtCs3bJEMBXHbwl_4core3num5errorNtB5_13ParseIntErrorNtNtB9_3fmt5Debug3fmt:
	.cfi_startproc
	sub	sp, sp, #32
	.cfi_def_cfa_offset 32
	stp	x29, x30, [sp, #16]
	add	x29, sp, #16
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	mov	x8, x1
	str	x0, [sp, #8]
Lloh132:
	adrp	x1, l_anon.b8f6fedf4e81f24af0c924d0260478db.32@PAGE
Lloh133:
	add	x1, x1, l_anon.b8f6fedf4e81f24af0c924d0260478db.32@PAGEOFF
Lloh134:
	adrp	x3, l_anon.b8f6fedf4e81f24af0c924d0260478db.33@PAGE
Lloh135:
	add	x3, x3, l_anon.b8f6fedf4e81f24af0c924d0260478db.33@PAGEOFF
Lloh136:
	adrp	x6, l_anon.b8f6fedf4e81f24af0c924d0260478db.31@PAGE
Lloh137:
	add	x6, x6, l_anon.b8f6fedf4e81f24af0c924d0260478db.31@PAGEOFF
	add	x5, sp, #8
	mov	x0, x8
	mov	w2, #13
	mov	w4, #4
	bl	__RNvMsa_NtCs3bJEMBXHbwl_4core3fmtNtB5_9Formatter26debug_struct_field1_finish
	.cfi_def_cfa wsp, 32
	ldp	x29, x30, [sp, #16]
	add	sp, sp, #32
	.cfi_def_cfa_offset 0
	.cfi_restore w30
	.cfi_restore w29
	ret
	.loh AdrpAdd	Lloh136, Lloh137
	.loh AdrpAdd	Lloh134, Lloh135
	.loh AdrpAdd	Lloh132, Lloh133
	.cfi_endproc

	.p2align	2
__RNvXsq_NtCs8Hh7wWMBHrQ_5alloc6stringNtB5_6StringNtNtCs3bJEMBXHbwl_4core3fmt7Display3fmt:
	.cfi_startproc
	mov	x2, x1
	ldp	x8, x1, [x0, #8]
	mov	x0, x8
	b	__RNvXsi_NtCs3bJEMBXHbwl_4core3fmteNtB5_7Display3fmt
	.cfi_endproc

	.p2align	2
__RNvXsr_NtCs8Hh7wWMBHrQ_5alloc6stringNtB5_6StringNtNtCs3bJEMBXHbwl_4core3fmt5Debug3fmt:
	.cfi_startproc
	mov	x2, x1
	ldp	x8, x1, [x0, #8]
	mov	x0, x8
	b	__RNvXsh_NtCs3bJEMBXHbwl_4core3fmteNtB5_5Debug3fmt
	.cfi_endproc

	.globl	_main
	.p2align	2
_main:
	.cfi_startproc
	sub	sp, sp, #32
	stp	x29, x30, [sp, #16]
	add	x29, sp, #16
	.cfi_def_cfa w29, 16
	.cfi_offset w30, -8
	.cfi_offset w29, -16
	mov	x3, x1
	sxtw	x2, w0
Lloh138:
	adrp	x8, __RNvCs4ke2dbba7n7_5micro4main@PAGE
Lloh139:
	add	x8, x8, __RNvCs4ke2dbba7n7_5micro4main@PAGEOFF
	str	x8, [sp, #8]
Lloh140:
	adrp	x1, l_anon.b8f6fedf4e81f24af0c924d0260478db.2@PAGE
Lloh141:
	add	x1, x1, l_anon.b8f6fedf4e81f24af0c924d0260478db.2@PAGEOFF
	add	x0, sp, #8
	mov	w4, #0
	bl	__RNvNtCsdnanKjkF2cC_3std2rt19lang_start_internal
	ldp	x29, x30, [sp, #16]
	add	sp, sp, #32
	ret
	.loh AdrpAdd	Lloh140, Lloh141
	.loh AdrpAdd	Lloh138, Lloh139
	.cfi_endproc

	.section	__DATA,__const
	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.0:
	.asciz	"\000\000\000\000\000\000\000\000\b\000\000\000\000\000\000\000\b\000\000\000\000\000\000"
	.quad	__RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRhNtB6_5Debug3fmtCs4ke2dbba7n7_5micro

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.1:
	.asciz	"\000\000\000\000\000\000\000\000\b\000\000\000\000\000\000\000\b\000\000\000\000\000\000"
	.quad	__RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRINtNtB8_6result6ResultINtNtCs8Hh7wWMBHrQ_5alloc3vec3VechENtNtBX_6string6StringENtB6_5Debug3fmtCs4ke2dbba7n7_5micro

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.2:
	.asciz	"\000\000\000\000\000\000\000\000\b\000\000\000\000\000\000\000\b\000\000\000\000\000\000"
	.quad	__RNSNvYNCINvNtCsdnanKjkF2cC_3std2rt10lang_startuE0INtNtNtCs3bJEMBXHbwl_4core3ops8function6FnOnceuE9call_once6vtableCs4ke2dbba7n7_5micro
	.quad	__RNCINvNtCsdnanKjkF2cC_3std2rt10lang_startuE0Cs4ke2dbba7n7_5micro
	.quad	__RNCINvNtCsdnanKjkF2cC_3std2rt10lang_startuE0Cs4ke2dbba7n7_5micro

	.section	__TEXT,__cstring,cstring_literals
l_anon.b8f6fedf4e81f24af0c924d0260478db.3:
	.asciz	"/opt/benchmark/user/repos/mintx/work/performance-ten-20261023/10-quality/micro.rs"

	.section	__TEXT,__literal4,4byte_literals
l_anon.b8f6fedf4e81f24af0c924d0260478db.4:
	.ascii	"ACGT"

	.section	__DATA,__const
	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.5:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000\340\000\000\000\t\000\000"

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.6:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000\341\000\000\000\030\000\000"

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.7:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000\341\000\000\0002\000\000"

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.8:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000\341\000\000\000>\000\000"

	.section	__TEXT,__cstring,cstring_literals
l_anon.b8f6fedf4e81f24af0c924d0260478db.9:
	.asciz	"\300\001 \300\001 \300\001 \300\001\n"

	.section	__DATA,__const
	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.10:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000\345\000\000\000z\000\000"

	.section	__TEXT,__cstring,cstring_literals
l_anon.b8f6fedf4e81f24af0c924d0260478db.11:
	.asciz	"\tverified=\300\001\n"

	.section	__TEXT,__const
l_anon.b8f6fedf4e81f24af0c924d0260478db.12:
	.ascii	"ACGTacgtUuNnX-"

	.section	__DATA,__const
	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.13:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000\332\000\000\000\007\000\000"

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.14:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000\322\000\000\000 \000\000"

	.section	__TEXT,__cstring,cstring_literals
l_anon.b8f6fedf4e81f24af0c924d0260478db.15:
	.asciz	"\002n=\300\007 style=\300\003 k=\300"

	.section	__DATA,__const
	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.16:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000\321\000\000\000+\000\000"

	.section	__TEXT,__literal4,4byte_literals
l_anon.b8f6fedf4e81f24af0c924d0260478db.17:
	.ascii	"case"

	.section	__DATA,__const
	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.18:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000\300\000\000\000!\000\000"

	.section	__TEXT,__cstring,cstring_literals
l_anon.b8f6fedf4e81f24af0c924d0260478db.19:
	.asciz	"\"sequence/quality length mismatch: \300\004 != \300"

	.section	__DATA,__const
	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.20:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000i\000\000\000\033\000\000"

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.21:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000w\000\000\000\023\000\000"

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.22:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000\245\000\000\000\033\000\000"

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.23:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000\263\000\000\000\023\000\000"

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.24:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000\224\000\000\000\037\000\000"

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.25:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000\231\000\000\000\027\000\000"

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.26:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000L\000\000\000\t\000\000"

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.27:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.3
	.asciz	"G\000\000\000\000\000\000\000N\000\000\000\t\000\000"

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.28:
	.quad	__RINvNtCs3bJEMBXHbwl_4core3ptr9drop_glueNtNtCs8Hh7wWMBHrQ_5alloc6string6StringECs4ke2dbba7n7_5micro
	.asciz	"\030\000\000\000\000\000\000\000\b\000\000\000\000\000\000"
	.quad	__RNvXsr_NtCs8Hh7wWMBHrQ_5alloc6stringNtB5_6StringNtNtCs3bJEMBXHbwl_4core3fmt5Debug3fmt

	.section	__TEXT,__const
l_anon.b8f6fedf4e81f24af0c924d0260478db.29:
	.ascii	"called `Result::unwrap()` on an `Err` value"

	.section	__DATA,__const
	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.30:
	.asciz	"\000\000\000\000\000\000\000\000\001\000\000\000\000\000\000\000\001\000\000\000\000\000\000"
	.quad	__RNvXsd_NtNtCs3bJEMBXHbwl_4core3num5errorNtB5_13ParseIntErrorNtNtB9_3fmt5Debug3fmt

	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.31:
	.asciz	"\000\000\000\000\000\000\000\000\b\000\000\000\000\000\000\000\b\000\000\000\000\000\000"
	.quad	__RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRNtNtNtB8_3num5error12IntErrorKindNtB6_5Debug3fmtCs4ke2dbba7n7_5micro

	.section	__TEXT,__const
l_anon.b8f6fedf4e81f24af0c924d0260478db.32:
	.ascii	"ParseIntError"

	.section	__TEXT,__literal4,4byte_literals
l_anon.b8f6fedf4e81f24af0c924d0260478db.33:
	.ascii	"kind"

	.section	__TEXT,__const
l_anon.b8f6fedf4e81f24af0c924d0260478db.34:
	.ascii	"Empty"

l_anon.b8f6fedf4e81f24af0c924d0260478db.35:
	.ascii	"InvalidDigit"

l_anon.b8f6fedf4e81f24af0c924d0260478db.36:
	.ascii	"PosOverflow"

l_anon.b8f6fedf4e81f24af0c924d0260478db.37:
	.ascii	"NegOverflow"

	.section	__TEXT,__literal4,4byte_literals
l_anon.b8f6fedf4e81f24af0c924d0260478db.38:
	.ascii	"Zero"

	.section	__TEXT,__const
l_anon.b8f6fedf4e81f24af0c924d0260478db.39:
	.ascii	"NotAPowerOfTwo"

	.section	__DATA,__const
	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.40:
	.asciz	"\000\000\000\000\000\000\000\000\b\000\000\000\000\000\000\000\b\000\000\000\000\000\000"
	.quad	__RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRINtNtCs8Hh7wWMBHrQ_5alloc3vec3VechENtB6_5Debug3fmtCs4ke2dbba7n7_5micro

	.section	__TEXT,__const
l_anon.b8f6fedf4e81f24af0c924d0260478db.41:
	.ascii	"Ok"

	.section	__DATA,__const
	.p2align	3, 0x0
l_anon.b8f6fedf4e81f24af0c924d0260478db.42:
	.asciz	"\000\000\000\000\000\000\000\000\b\000\000\000\000\000\000\000\b\000\000\000\000\000\000"
	.quad	__RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRNtNtCs8Hh7wWMBHrQ_5alloc6string6StringNtB6_5Debug3fmtCs4ke2dbba7n7_5micro

	.section	__TEXT,__const
l_anon.b8f6fedf4e81f24af0c924d0260478db.43:
	.ascii	"Err"

	.p2align	3, 0x0
l_switch.table._RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRNtNtNtB8_3num5error12IntErrorKindNtB6_5Debug3fmtCs4ke2dbba7n7_5micro:
	.ascii	"\005\f\013\013\004\016"

	.section	__DATA,__const
	.p2align	3, 0x0
l_switch.table._RNvXs1g_NtCs3bJEMBXHbwl_4core3fmtRNtNtNtB8_3num5error12IntErrorKindNtB6_5Debug3fmtCs4ke2dbba7n7_5micro.87:
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.34
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.35
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.36
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.37
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.38
	.quad	l_anon.b8f6fedf4e81f24af0c924d0260478db.39

.subsections_via_symbols
