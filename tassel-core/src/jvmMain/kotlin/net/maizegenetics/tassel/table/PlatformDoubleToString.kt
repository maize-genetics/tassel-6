package net.maizegenetics.tassel.table

/** The JDK's spelling, which is Java's by definition (tassel-6#278). */
internal actual fun platformDoubleToString(value: Double): String = java.lang.Double.toString(value)
