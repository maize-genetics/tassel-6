package net.maizegenetics.tassel.table

/**
 * The target's [doubleToString]: Java's `Double.toString` spelling of [value].
 *
 * On the JVM this is the JDK's own `Double.toString`. Since JDK 19 that is the shortest decimal that reads back as the
 * value, the one nearest the value when two are as short, laid out as Java always has, and TASSEL 6 runs on JDK 25
 * (ADR-0011). That is what [portableDoubleToString] computes from the same digits. On the JVM the portable path only
 * re-checks and re-lays out a spelling that is already right. For the 16 and 17 digit values that fill a
 * full-precision report, the re-check means expanding the value exactly to confirm that no shorter decimal reads back
 * (tassel-6#278). `ShortestDecimalJvmTest` compares the two paths value class by value class.
 *
 * wasmJs and Native return [portableDoubleToString], whose digits come from Kotlin and are not always Java's.
 */
internal expect fun platformDoubleToString(value: Double): String
