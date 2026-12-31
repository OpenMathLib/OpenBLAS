/* Full chunks keep one logical index per lane. With more than one
 * chunk the lowest numbered winning lane need not be the earliest
 * match. Reduce the saved indices of exactly the winning lanes. */
static inline BLASLONG first_extreme_index(UINT_V_T indices, MASK_T winners,
                                          size_t vl, size_t processed)
{
#ifdef RISCV_0p10_INTRINSICS
    /* Keep the existing T-Head intrinsic path. */
    UINT_V_T compressed;
    compressed = VCOMPRESS(indices, winners, vl);
    return VMV_X(compressed);
#else
    if (processed == vl)
        return __riscv_vfirst(winners, vl);
#ifdef DOUBLE
    vuint64m1_t seed = __riscv_vmv_v_x_u64m1(~(uint64_t)0, 1);
    return __riscv_vmv_x_s_u64m1_u64(__riscv_vredminu(winners, indices, seed, vl));
#else
    vuint32m1_t seed = __riscv_vmv_v_x_u32m1(~(uint32_t)0, 1);
    return __riscv_vmv_x_s_u32m1_u32(__riscv_vredminu(winners, indices, seed, vl));
#endif
#endif
}
