import org.jetbrains.kotlin.gradle.tasks.KotlinJvmCompile

// GLM benchmark spike (TASSEL 5 vs TASSEL 6). Not part of the shipped program; compiled only with
// -Ptassel.spikes=true. See spikes/glm-bench/README.md.
plugins {
    alias(libs.plugins.kotlin.jvm)
    alias(libs.plugins.ktlint)
}

kotlin {
    jvmToolchain(libs.versions.jdk.get().toInt())
}

dependencies {
    implementation(project(":tassel-core"))
    implementation(libs.kotlinx.coroutines.core)
    implementation(libs.kotlinx.io.core)
}

// The kernels under test (glm, glmReference, GlmFastTuning, GlmFastStats) are `internal` to tassel-core. A benchmark
// that must not change production code reads them as a friend module, the way a module's own tests do. This is a
// spike-only arrangement: nothing shipped depends on it.
val coreJvm = configurations.compileClasspath.map { classpath ->
    classpath.filter { it.path.contains("tassel-core") }
}
tasks.withType<KotlinJvmCompile>().configureEach {
    friendPaths.from(coreJvm)
}

// Writes the runtime classpath, so scripts/bench/glm/run-glm-benchmarks.sh can launch each measurement as its own
// `java` process with the same JVM flags it gives TASSEL 5.
val writeClasspath by tasks.registering {
    description = "Build the GLM benchmark and write its runtime classpath to build/glm-bench/classpath.txt."
    val runtime = sourceSets.main.map { it.runtimeClasspath }
    val output = layout.buildDirectory.file("glm-bench/classpath.txt")
    dependsOn(tasks.named("classes"))
    dependsOn(runtime)
    outputs.file(output)
    outputs.upToDateWhen { false }
    doLast {
        output.get().asFile.apply {
            parentFile.mkdirs()
            writeText(runtime.get().files.joinToString(File.pathSeparator) { it.absolutePath })
        }
    }
}
