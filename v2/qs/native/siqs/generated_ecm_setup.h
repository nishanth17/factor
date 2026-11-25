/* Generated from Factor's sigma=6+index Suyama identities.
 * Regenerate with word_ecm_plan --setup-output. */
typedef struct { uint32_t x, z; uint64_t negative, denominator; }
    nqs_ecm_setup;
static const nqs_ecm_setup generated_setups[32] = {
    {29791U, 13824U, UINT64_C(40131), UINT64_C(11439744)},
    {85184U, 21952U, UINT64_C(655360), UINT64_C(38162432)},
    {205379U, 32768U, UINT64_C(4113747), UINT64_C(105154048)},
    {438976U, 46656U, UINT64_C(16896000), UINT64_C(252850176)},
    {857375U, 64000U, UINT64_C(54071875), UINT64_C(548720000)},
    {1560896U, 85184U, UINT64_C(146313216), UINT64_C(1098870784)},
    {2685619U, 110592U, UINT64_C(350410515), UINT64_C(2062555392)},
    {4410944U, 140608U, UINT64_C(764280832), UINT64_C(3669905408)},
    {6967871U, 175616U, UINT64_C(1547575875), UINT64_C(6243212416)},
    {10648000U, 216000U, UINT64_C(2949120000), UINT64_C(10222080000)},
    {15813251U, 262144U, UINT64_C(5342528851), UINT64_C(16192769024)},
    {22906304U, 314432U, UINT64_C(9271480320), UINT64_C(24922058752)},
    {32461759U, 373248U, UINT64_C(15506230467), UINT64_C(37395946368)},
    {45118016U, 438976U, UINT64_C(25113088000), UINT64_C(54863507456)},
    {61629875U, 512000U, UINT64_C(39538681875), UINT64_C(78886240000)},
    {82881856U, 592704U, UINT64_C(60710977536), UINT64_C(111393214464)},
    {109902239U, 681472U, UINT64_C(91159118275), UINT64_C(154742352512)},
    {143877824U, 778688U, UINT64_C(134154289152), UINT64_C(211788156928)},
    {186169411U, 884736U, UINT64_C(193873921875), UINT64_C(285956215296)},
    {238328000U, 1000000U, UINT64_C(275591680000), UINT64_C(381324800000)},
    {302111711U, 1124864U, UINT64_C(385895784771), UINT64_C(502713887104)},
    {379503424U, 1259712U, UINT64_C(532938362880), UINT64_C(655781916672)},
    {472729139U, 1404928U, UINT64_C(726718618387), UINT64_C(847130617088)},
    {584277056U, 1560896U, UINT64_C(979402752000), UINT64_C(1084418215936)},
    {716917375U, 1728000U, UINT64_C(1305683671875), UINT64_C(1376481360000)},
    {873722816U, 1906624U, UINT64_C(1723183661056), UINT64_C(1733466066944)},
    {1058089859U, 2097152U, UINT64_C(2252903287635), UINT64_C(2166968031232)},
    {1273760704U, 2299968U, UINT64_C(2919719964672), UINT64_C(2690182606848)},
    {1524845951U, 2515456U, UINT64_C(3752939687875), UINT64_C(3318064789376)},
    {1815848000U, 2744000U, UINT64_C(4786905600000), UINT64_C(4067499520000)},
    {2151685171U, 2985984U, UINT64_C(6061667151891), UINT64_C(4957482633984)},
    {2537716544U, 3241792U, UINT64_C(7623713751040), UINT64_C(6009312776192)},
};
static int generated_setup_unit(uint64_t n, unsigned curve) {
    switch (curve) {
    case 0: return n % 3U && n % 5U && n % 7U && n % 11U && n % 13U && n % 23U;
    case 1: return n % 3U && n % 5U && n % 13U;
    case 2: return n % 3U && n % 5U && n % 7U && n % 11U && n % 13U && n % 19U && n % 29U;
    case 3: return n % 3U && n % 5U && n % 7U && n % 11U;
    case 4: return n % 3U && n % 5U && n % 7U && n % 11U && n % 13U;
    case 5: return n % 3U && n % 5U && n % 7U && n % 19U;
    case 6: return n % 3U && n % 5U && n % 7U && n % 11U && n % 13U && n % 17U && n % 31U && n % 41U;
    case 7: return n % 3U && n % 5U && n % 7U && n % 11U && n % 17U;
#if NQS_GENERATED_SETUP_CERTIFICATES == 32
    case 8: return n % 3U && n % 5U && n % 11U && n % 13U && n % 17U && n % 19U && n % 37U && n % 47U;
    case 9: return n % 3U && n % 5U && n % 7U;
    case 10: return n % 3U && n % 5U && n % 7U && n % 11U && n % 13U && n % 17U && n % 19U && n % 43U && n % 53U;
    case 11: return n % 3U && n % 5U && n % 7U && n % 11U && n % 23U;
    case 12: return n % 3U && n % 5U && n % 7U && n % 13U && n % 17U && n % 19U && n % 23U && n % 59U;
    case 13: return n % 3U && n % 5U && n % 7U && n % 11U && n % 13U && n % 31U;
    case 14: return n % 3U && n % 5U && n % 7U && n % 11U && n % 13U && n % 17U && n % 19U && n % 23U;
    case 15: return n % 3U && n % 5U && n % 11U && n % 13U && n % 17U && n % 29U;
    case 16: return n % 3U && n % 5U && n % 7U && n % 17U && n % 19U && n % 23U && n % 61U && n % 71U;
    case 17: return n % 3U && n % 5U && n % 7U && n % 11U && n % 13U && n % 37U;
    case 18: return n % 3U && n % 5U && n % 7U && n % 11U && n % 19U && n % 23U && n % 29U && n % 67U;
    case 19: return n % 3U && n % 5U && n % 7U && n % 11U && n % 13U;
    case 20: return n % 3U && n % 5U && n % 7U && n % 23U && n % 29U && n % 31U && n % 73U && n % 83U;
    case 21: return n % 3U && n % 5U && n % 7U && n % 11U && n % 13U && n % 19U && n % 43U;
    case 22: return n % 3U && n % 5U && n % 11U && n % 23U && n % 29U && n % 31U && n % 79U && n % 89U;
    case 23: return n % 3U && n % 5U && n % 7U && n % 13U && n % 17U && n % 23U && n % 41U;
    case 24: return n % 3U && n % 5U && n % 7U && n % 11U && n % 17U && n % 19U && n % 29U && n % 31U;
    case 25: return n % 3U && n % 5U && n % 7U && n % 11U && n % 13U && n % 17U;
    case 26: return n % 3U && n % 5U && n % 7U && n % 11U && n % 13U && n % 29U && n % 31U && n % 37U && n % 101U;
    case 27: return n % 3U && n % 5U && n % 7U && n % 13U && n % 17U && n % 19U && n % 47U;
    case 28: return n % 3U && n % 5U && n % 7U && n % 11U && n % 13U && n % 29U && n % 31U && n % 37U && n % 97U && n % 107U;
    case 29: return n % 3U && n % 5U && n % 11U && n % 17U && n % 19U;
    case 30: return n % 3U && n % 5U && n % 7U && n % 11U && n % 13U && n % 31U && n % 37U && n % 41U && n % 103U && n % 113U;
    case 31: return n % 3U && n % 5U && n % 7U && n % 17U && n % 19U && n % 29U && n % 53U;
#endif
    default: return 0;
    }
}
