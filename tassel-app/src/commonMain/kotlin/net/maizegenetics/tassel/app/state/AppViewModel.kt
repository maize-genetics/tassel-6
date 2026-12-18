package net.maizegenetics.tassel.app.state

import kotlinx.coroutines.CoroutineScope
import kotlinx.coroutines.CoroutineStart
import kotlinx.coroutines.Job
import kotlinx.coroutines.NonCancellable
import kotlinx.coroutines.flow.MutableStateFlow
import kotlinx.coroutines.flow.StateFlow
import kotlinx.coroutines.flow.asStateFlow
import kotlinx.coroutines.launch
import kotlinx.coroutines.withContext
import kotlinx.coroutines.yield
import net.maizegenetics.tassel.analysis.PhenotypeTransformResult
import net.maizegenetics.tassel.app.analysis.AnalysisEngine
import net.maizegenetics.tassel.app.analysis.Chart
import net.maizegenetics.tassel.app.analysis.analysisForm
import net.maizegenetics.tassel.app.analysis.resultParts
import net.maizegenetics.tassel.app.analysis.withProblems
import net.maizegenetics.tassel.app.chart.PlotKind
import net.maizegenetics.tassel.app.chart.TraitPoints
import net.maizegenetics.tassel.app.chart.plotFileName
import net.maizegenetics.tassel.app.chart.writePlotSvg
import net.maizegenetics.tassel.app.data.FileContent
import net.maizegenetics.tassel.app.data.GenotypeFile
import net.maizegenetics.tassel.app.data.GenotypeFiles
import net.maizegenetics.tassel.app.data.OpenPlan
import net.maizegenetics.tassel.app.data.RegionSource
import net.maizegenetics.tassel.app.data.kind
import net.maizegenetics.tassel.app.data.openRegionSource
import net.maizegenetics.tassel.app.data.readGenotypes
import net.maizegenetics.tassel.app.data.readKinship
import net.maizegenetics.tassel.app.data.readPhenotype
import net.maizegenetics.tassel.app.data.resolveOpen
import net.maizegenetics.tassel.app.data.validateRegion
import net.maizegenetics.tassel.app.export.GenotypeExportFormat
import net.maizegenetics.tassel.app.export.ResultFiles
import net.maizegenetics.tassel.app.export.appendText
import net.maizegenetics.tassel.app.export.genotypeFileName
import net.maizegenetics.tassel.app.export.phenotypeFileName
import net.maizegenetics.tassel.app.export.writeGenotype
import net.maizegenetics.tassel.app.export.writePhenotype
import net.maizegenetics.tassel.app.logAppMessage
import net.maizegenetics.tassel.app.yieldToEventLoop
import net.maizegenetics.tassel.association.AssociationTable
import net.maizegenetics.tassel.distance.DistanceMatrix
import net.maizegenetics.tassel.engine.DataHandle
import net.maizegenetics.tassel.engine.RunRequest
import net.maizegenetics.tassel.genotype.GenotypeTable
import net.maizegenetics.tassel.io.parseVcfRegion
import net.maizegenetics.tassel.join.GenotypePhenotype
import net.maizegenetics.tassel.ops.InvalidParametersException
import net.maizegenetics.tassel.ops.Progress
import net.maizegenetics.tassel.ops.ProgressReporter
import net.maizegenetics.tassel.phenotype.PhenotypeTable
import kotlin.coroutines.CoroutineContext
import kotlin.coroutines.EmptyCoroutineContext
import kotlin.coroutines.cancellation.CancellationException

/**
 * The view model for the one screen the app has: holds [state], takes [AppEvent]s, and owns the coroutines that
 * read a file and run an analysis. Unidirectional, as `.cursor/rules/compose-ui.mdc` requires.
 *
 * @param files where genotype files come from on this target.
 * @param engine the engine analyses run on. The UI never calls an analysis directly.
 * @param results where an exported result is written on this target.
 * @param scope the scope loads and runs happen in; it should live as long as the screen.
 * @param readContext the context genotype parsing runs on. Desktop passes a background dispatcher. The browser has
 *   one thread and no worker here, so it passes [EmptyCoroutineContext] and the parse runs on the UI thread,
 *   giving it back at every progress report (ADR-0019) so the page keeps drawing.
 * @param openIndexed opens a bgzipped VCF or BCF with its index. Tests pass a fake so the region step needs no
 *   BGZF bytes.
 */
class AppViewModel internal constructor(
    private val files: GenotypeFiles,
    private val engine: AnalysisEngine,
    private val results: ResultFiles,
    private val scope: CoroutineScope,
    private val readContext: CoroutineContext = EmptyCoroutineContext,
    private val openIndexed: suspend (GenotypeFile, GenotypeFile) -> RegionSource = ::openRegionSource,
) {
    private val mutableState = MutableStateFlow(AppState())

    /** The current UI state. */
    val state: StateFlow<AppState> = mutableState.asStateFlow()

    private var load: Job? = null
    private var run: Job? = null
    private var export: Job? = null
    private var nextId = 1L

    /** The indexed VCF or BCF behind [RegionPrompt], open until Load, Cancel, or another file replaces it. */
    private var session: RegionSource? = null

    /** Handles the engine issued for each dataset, so a second analysis of the same data uploads nothing again. */
    private val handles = mutableMapOf<Long, DataHandle>()

    init {
        // Forms are generated from whatever the engine says it can run, so the app never names an operation.
        scope.launch { mutate { copy(operations = engine.operations()) } }
    }

    /** Applies one user action. Returns at once; work continues in [scope]. */
    fun handle(event: AppEvent) {
        when (event) {
            AppEvent.OpenTutorial -> open {
                // Named, not sniffed: the tutorial is known, and in the browser a sniff would fetch it twice.
                val phenotypes = files.tutorialPhenotypes()
                val kinship = listOfNotNull(files.tutorialKinship())
                Picked(
                    listOf(files.tutorial()) + phenotypes + kinship,
                    listOf(FileContent.Genotype) + phenotypes.map { FileContent.Phenotype } +
                        kinship.map { FileContent.Matrix },
                )
            }
            AppEvent.OpenFile -> open { files.choose()?.let { Picked(it) } }
            is AppEvent.SetRegion -> setRegion(event.text)
            is AppEvent.UseContig -> setRegion(event.name)
            AppEvent.ConfirmRegion -> confirmRegion()
            AppEvent.CancelRegion -> cancelRegion()
            is AppEvent.ToggleChecked -> toggleChecked(event.id)
            is AppEvent.Select -> mutate {
                copy(showing = Showing.Dataset(event.id), checked = emptyList()).withApplicableForm()
            }
            is AppEvent.Close -> close(event.id)
            is AppEvent.ExportDataset -> exportDataset(event.id, event.format)
            is AppEvent.ShowForm -> showForm(event.operationId)
            is AppEvent.SetParameter -> mutate { copy(form = form?.with(event.name, event.value)) }
            AppEvent.CloseForm -> mutate { copy(form = null) }
            AppEvent.Run -> runAnalysis()
            AppEvent.Cancel -> {
                load?.cancel()
                run?.cancel()
            }
            is AppEvent.SelectResult -> mutate {
                copy(showing = Showing.Result(event.id, event.part), checked = emptyList()).withApplicableForm()
            }
            is AppEvent.CloseResult -> mutate {
                copy(results = results.filterNot { it.id == event.id }, showing = showingAfterClose(event.id))
            }
            AppEvent.ExportResult -> exportResult()
            is AppEvent.ExportPlot -> exportPlot(event.kind, event.trait)
            AppEvent.DismissFailure -> mutate { copy(activity = Activity.Idle) }
        }
    }

    /**
     * Reads the files [choose] returns, if any.
     *
     * A HapMap, plain VCF, or whole BCF is added to the tree. A bgzipped VCF with its index, or a BCF with its
     * `.csi`, opens the region step; the sites are read later, from [confirmRegion]. One load at a time: a second
     * request cancels the first, so a user who picks another file while a big one is parsing does not leave two
     * readers competing for the browser's single thread.
     */
    private fun open(choose: suspend () -> Picked?) {
        load?.cancel()
        // UNDISPATCHED so that clicking "Open file" shows the file dialog in the same frame as the click.
        load = scope.launch(start = CoroutineStart.UNDISPATCHED) {
            // The body can run before `load =` returns. Record the job first so a fast read can tell itself from
            // the load that this one replaced.
            load = coroutineContext[Job]
            var name = ""
            var opened: RegionSource? = null
            var published = false
            try {
                val picked = choose() ?: run {
                    // The previous load was cancelled to show this dialog. Cancelling the dialog must not leave its
                    // banner up. A region step that was already on screen stays until a file is actually picked.
                    if (load === coroutineContext[Job] && mutableState.value.activity is Activity.Loading) {
                        mutate { copy(activity = Activity.Idle) }
                    }
                    return@launch
                }
                closeSession()
                mutate { copy(region = null) }
                // A phenotype or a kinship is told from a genotype by its first lines, so all three can be opened
                // together (the tutorial does). The genotype goes first and stays on screen; the phenotypes and then
                // the matrices are added beneath it.
                mutate {
                    val first = picked.files.firstOrNull()?.name.orEmpty()
                    copy(activity = Activity.Loading(first, Progress(0, 0, "Opening $first")))
                }
                val kinds = picked.kinds ?: picked.files.map { it.kind() }
                fun ofKind(kind: FileContent) = picked.files.filterIndexed { index, _ -> kinds[index] == kind }
                val phenotypes = ofKind(FileContent.Phenotype)
                val matrices = ofKind(FileContent.Matrix)
                val genotypeFiles = ofKind(FileContent.Genotype)
                val plan = if (genotypeFiles.isEmpty()) null else resolveOpen(genotypeFiles)
                if (plan != null) {
                    when (plan) {
                        is OpenPlan.Rejected ->
                            mutate { copy(activity = Activity.Failed(plan.name, plan.message)) }
                        is OpenPlan.WholeFile -> {
                            name = plan.file.name
                            mutate { copy(activity = Activity.Loading(name, Progress(0, 0, "Opening $name"))) }
                            val table = withContext(readContext) { plan.file.readGenotypes(loadProgress()) }
                            add(name, table)
                            mutate { copy(activity = Activity.Idle) }
                        }
                        is OpenPlan.Indexed -> {
                            name = plan.data.name
                            mutate {
                                copy(activity = Activity.Loading(name, Progress(0, 0, "Reading index of $name")))
                            }
                            val indexed = withContext(readContext) { openIndexed(plan.data, plan.index) }
                            opened = indexed
                            session = indexed
                            val names = indexed.contigs.map { it.name }
                            mutate {
                                copy(
                                    activity = Activity.Idle,
                                    region = RegionPrompt(
                                        fileName = plan.data.name,
                                        contigs = indexed.contigs.map { ContigRow(it.name, it.length) },
                                        text = "",
                                        message = validateRegion("", names),
                                    ),
                                )
                            }
                            published = true
                        }
                    }
                }
                if (plan is OpenPlan.Rejected) return@launch
                val shownBefore = state.value.showing
                for (file in phenotypes) {
                    name = file.name
                    mutate { copy(activity = Activity.Loading(name, Progress(0, 0, "Opening $name"))) }
                    val table = withContext(readContext) { file.readPhenotype(loadProgress()) }
                    add(name, table)
                    mutate { copy(activity = Activity.Idle) }
                }
                for (file in matrices) {
                    name = file.name
                    mutate { copy(activity = Activity.Loading(name, Progress(0, 0, "Opening $name"))) }
                    val matrix = withContext(readContext) { file.readKinship(loadProgress()) }
                    add(name, DatasetData.Kinship(matrix))
                    mutate { copy(activity = Activity.Idle) }
                }
                if (plan != null && (phenotypes + matrices).isNotEmpty()) mutate { copy(showing = shownBefore) }
            } catch (failure: CancellationException) {
                if (!published) {
                    opened?.close()
                    if (session === opened) session = null
                }
                if (load === coroutineContext[Job]) mutate { copy(activity = Activity.Idle) }
                throw failure
            } catch (failure: Exception) {
                if (!published) {
                    opened?.close()
                    if (session === opened) session = null
                }
                mutate {
                    copy(
                        activity = Activity.Failed(name, failure.message ?: failure.toString()),
                        region = null,
                    )
                }
            }
        }
    }

    /** Puts [text] in the region step and validates it. Load is what starts the read. */
    private fun setRegion(text: String) {
        val prompt = state.value.region ?: return
        mutate {
            copy(
                region = prompt.copy(
                    text = text,
                    message = validateRegion(text, prompt.contigs.map { it.name }),
                ),
            )
        }
    }

    /** Closes the region step and the indexed file behind it. No dataset is added. */
    private fun cancelRegion() {
        closeSession()
        mutate { copy(region = null) }
    }

    /**
     * Reads the region in the prompt.
     *
     * Validation has to pass first. The prompt is cleared before the read, and Cancel cancels [load]. The dataset
     * name keeps the region, so two loads of one file stay distinct in the tree.
     */
    private fun confirmRegion() {
        val prompt = state.value.region ?: return
        val current = session ?: return
        val names = prompt.contigs.map { it.name }
        val problem = validateRegion(prompt.text, names)
        if (problem != null) {
            mutate { copy(region = prompt.copy(message = problem)) }
            return
        }
        val region = parseVcfRegion(prompt.text.trim())
        val label = "${prompt.fileName} [${prompt.text.trim()}]"
        session = null
        load?.cancel()
        mutate {
            copy(
                region = null,
                activity = Activity.Loading(prompt.fileName, Progress(0, 0, "Reading ${prompt.fileName}")),
            )
        }
        // UNDISPATCHED so Cancel cannot arrive before the try/finally that closes [current] is in place.
        load = scope.launch(start = CoroutineStart.UNDISPATCHED) {
            load = coroutineContext[Job]
            try {
                // Close inside the context. The BGZF readahead window is a child of that job, and withContext
                // does not return while a child is alive. Closing afterwards would wait forever.
                val table = withContext(readContext) {
                    try {
                        current.read(region, regionProgress())
                    } finally {
                        current.close()
                    }
                }
                add(label, table)
                if (load === coroutineContext[Job]) mutate { copy(activity = Activity.Idle) }
            } catch (failure: CancellationException) {
                if (load === coroutineContext[Job]) mutate { copy(activity = Activity.Idle) }
                throw failure
            } catch (failure: Exception) {
                if (load === coroutineContext[Job]) {
                    mutate {
                        copy(activity = Activity.Failed(prompt.fileName, failure.message ?: failure.toString()))
                    }
                }
            }
        }
    }

    /** Closes the indexed VCF held for the region step, if there is one. */
    private fun closeSession() {
        session?.close()
        session = null
    }

    /** Adds [table] to the tree under [name] and shows it. */
    private fun add(name: String, table: GenotypeTable): Dataset = add(name, DatasetData.Genotypes(table))

    /** Adds [table] to the tree under [name] and shows it. */
    private fun add(name: String, table: PhenotypeTable): Dataset = add(name, DatasetData.Phenotypes(table))

    private fun add(name: String, data: DatasetData): Dataset {
        val dataset = Dataset(nextId++, name, data)
        mutate { copy(datasets = datasets + dataset, showing = Showing.Dataset(dataset.id), checked = emptyList()) }
        return dataset
    }

    /** Drops a dataset and the results that hang off it, falling back to the last dataset left. */
    private fun close(id: Long) {
        // The engine keeps whatever it was given until it is told otherwise, so closing the dataset has to tell it.
        handles.remove(id)?.let { handle -> scope.launch { engine.release(handle) } }
        mutate {
            val remaining = datasets.filterNot { it.id == id }
            val keep = when (val shown = showing) {
                is Showing.Dataset -> shown.takeIf { shown.id != id }
                is Showing.Result -> shown.takeIf { results.firstOrNull { it.id == shown.id }?.datasetId != id }
                Showing.Nothing -> null
            }
            copy(
                datasets = remaining,
                results = results.filterNot { it.datasetId == id },
                checked = checked - id,
                showing = keep ?: remaining.lastOrNull()?.let { Showing.Dataset(it.id) } ?: Showing.Nothing,
            ).withApplicableForm()
        }
    }

    /**
     * Ticks or unticks [id]. The first tick while another dataset is shown ticks that one too, so "this and that" is
     * two clicks and the shown dataset is the first join input.
     */
    private fun toggleChecked(id: Long) = mutate {
        if (datasets.none { it.id == id }) return@mutate this
        val next = when {
            id in checked -> checked - id
            checked.isEmpty() -> listOfNotNull(selected?.id?.takeIf { it != id }) + id
            else -> checked + id
        }
        copy(checked = next).withApplicableForm()
    }

    /** Drops the open form when its operation cannot run on what is now selected. */
    private fun AppState.withApplicableForm(): AppState {
        val open = form ?: return this
        return if (availableOperations.any { it.id == open.operationId }) this else copy(form = null)
    }

    /** Opens the form for [operationId], prefilled with the spec's defaults. */
    private fun showForm(operationId: String) = mutate {
        val descriptor = operations.firstOrNull { it.id == operationId } ?: return@mutate this
        copy(form = analysisForm(descriptor))
    }

    /** What to show once the result with this [id] is gone: the dataset it belonged to, or nothing. */
    private fun AppState.showingAfterClose(id: Long): Showing {
        val shown = showing
        if (shown !is Showing.Result || shown.id != id) return shown
        return results.firstOrNull { it.id == id }?.let { Showing.Dataset(it.datasetId) } ?: Showing.Nothing
    }

    /**
     * Runs the open form against the shown dataset.
     *
     * Cancellation is the coroutine's: [AppEvent.Cancel] cancels this job, `LocalEngine` turns every progress
     * report into a cancellation check, and the operation stops at its next report. There is no separate cancel
     * call to make (ADR-0004).
     *
     * The [yield] before the run lets the "Running" banner reach the screen before the operation starts.
     * [runProgress] suspends again after each report is written into that banner. On the desktop that is a
     * coroutine yield; in the browser it is a timer tick, because a yield there does not reach
     * `requestAnimationFrame` (tassel-6#70). `LocalEngine` also yields when it forwards the report, which is
     * what makes the run interruptible (ADR-0019).
     */
    private fun runAnalysis() {
        val form = state.value.form ?: return
        val selection = state.value.selection
        if (selection.isEmpty()) return
        run?.cancel()
        run = scope.launch {
            // A join gets a one-off handle for its DataSet; a single dataset keeps the handle it was given.
            var transient: DataHandle? = null
            try {
                mutate {
                    copy(activity = Activity.Running(form.operationId, Progress(0, 0, "Running ${form.operationId}")))
                }
                yield()
                require(state.value.availableOperations.any { it.id == form.operationId }) {
                    "${form.operationId} does not take ${describe(selection)}"
                }
                // A `DataSet` operation always gets a DataSet, even of one genotype-phenotype pairing.
                val takesDataSet = state.value.operations.firstOrNull { it.id == form.operationId }?.inputType ==
                    DATASET_INPUT_TYPE
                val handle = if (selection.size == 1 && !takesDataSet) {
                    val only = selection[0]
                    handles.getOrPut(only.id) { engine.put(only.data.value) }
                } else {
                    engine.put(dataSetOf(selection)).also { transient = it }
                }
                val request = RunRequest(form.operationId, handle, form.parameters)
                val output = engine.run(request, runProgress()).let { result ->
                    // The app keeps the output itself, as a dataset or a result node, so the engine's copy would only
                    // outlive the node: a closed million-marker result stayed in memory (tassel-6#242).
                    try {
                        engine.result(result)
                    } finally {
                        withContext(NonCancellable) { engine.release(result) }
                    }
                }
                yield()
                show(selection, form.operationId, output)
                mutate { copy(activity = Activity.Idle, form = null) }
            } catch (failure: CancellationException) {
                // Only if no later run has started, so a cancelled run cannot clear its successor's banner.
                if (run === coroutineContext[Job]) mutate { copy(activity = Activity.Idle) }
                throw failure
            } catch (invalid: InvalidParametersException) {
                // Every bad field at once, back on the form the user is looking at.
                mutate { copy(activity = Activity.Idle, form = form.withProblems(invalid)) }
            } catch (failure: Exception) {
                mutate { copy(activity = Activity.Failed(form.operationId, failure.message ?: failure.toString())) }
            } finally {
                transient?.let { handle -> withContext(NonCancellable) { engine.release(handle) } }
            }
        }
    }

    /** `2 datasets` or `a phenotype dataset`, for the message when the form no longer fits the selection. */
    private fun describe(selection: List<Dataset>): String =
        if (selection.size == 1) "a ${selection[0].inputType} dataset" else "${selection.size} datasets"

    /**
     * Puts [output] where the user can see it: a genotype or phenotype table, a kinship, or a genotype-phenotype
     * pairing becomes another dataset in the tree, because that is what a filter, a transform, `kinship`, or a join
     * produces and what the next analysis takes as input; everything else becomes a result node under the first
     * dataset it was run on.
     *
     * A result's tables are prepared first, pausing between slices (`TableView.prepare`), so the frame that shows the
     * result does not index a million-row report in one piece (tassel-6#242).
     */
    private suspend fun show(selection: List<Dataset>, operationId: String, output: Any) {
        val first = selection.first()
        val source = if (selection.size ==
            1
        ) {
            first.name
        } else {
            selection.joinToString(" + ") { it.name.substringBefore('.') }
        }
        when (output) {
            is GenotypeTable -> {
                add("$source + $operationId", output)
                return
            }
            is PhenotypeTable -> {
                add("$source + $operationId", output)
                return
            }
            is PhenotypeTransformResult -> {
                output.warnings.forEach { logAppMessage("$operationId: $it") }
                add("$source + $operationId", output.table)
                return
            }
            is DistanceMatrix -> {
                add("$source + $operationId", DatasetData.Kinship(output))
                return
            }
            is GenotypePhenotype -> {
                add("$source + $operationId", DatasetData.GenotypePhenotype(output))
                return
            }
            // Each warning and note (lambda GC, tassel-6#207) already names the operation; the files are the reports a
            // run streamed (tassel-6#209).
            is AssociationTable -> {
                output.notes.forEach(::logAppMessage)
                output.warnings.forEach(::logAppMessage)
                output.files.forEach { logAppMessage("$operationId wrote $it") }
            }
        }
        val parts = resultParts(output, baseName(source, operationId))
        // A run that streamed every report to files of its own (mlm's outputFile) has nothing left to show.
        if (parts.isEmpty()) return
        for (part in parts) part.table.prepare { yieldToEventLoop() }
        val result = AnalysisResult(id = nextId++, datasetId = first.id, operationId = operationId, parts = parts)
        mutate { copy(results = results + result, showing = Showing.Result(result.id, 0)) }
    }

    /** Writes the shown pane of the shown result, in the TASSEL 5 text format its writer produces. */
    private fun exportResult() {
        val part = state.value.selectedPart ?: return
        export?.cancel()
        export = scope.launch(start = CoroutineStart.UNDISPATCHED) {
            saving(part.fileName) { results.save(part.fileName, part.write) }
        }
    }

    /**
     * Writes the [kind] plot of trait [trait] of the shown association pane as SVG, drawn again at the export's own
     * size. The points are read from the result, which the pane has already done, so this costs the drawing only.
     */
    private fun exportPlot(kind: PlotKind, trait: Int) {
        val part = state.value.selectedPart ?: return
        val plots = part.charts.firstNotNullOfOrNull { (it as? Chart.Manhattan)?.plots ?: (it as? Chart.QQ)?.plots }
            ?: return
        export?.cancel()
        export = scope.launch(start = CoroutineStart.UNDISPATCHED) {
            val points = plots.traits().getOrNull(trait) ?: return@launch
            val fileName = plotFileName(part.fileName, points.trait, kind)
            saving(fileName) {
                results.save(fileName) { sink ->
                    sink.appendText { writePlotSvg(kind, TraitPoints.of(points), it) { yieldToEventLoop() } }
                }
            }
        }
    }

    /**
     * Writes a dataset in [format]. The name is fixed before the save dialog, and the dialog does not
     * choose the writer. Only genotypes have a [format]; the rest are TASSEL text: a phenotype as `<Phenotype>`, a
     * kinship as the square matrix, and a genotype-phenotype pairing as its aligned phenotype, which is what
     * `tassel-cli` writes for one.
     */
    private fun exportDataset(id: Long, format: GenotypeExportFormat) {
        val dataset = state.value.datasets.firstOrNull { it.id == id } ?: return
        val data = dataset.data
        val fileName = when (data) {
            is DatasetData.Genotypes -> genotypeFileName(dataset.name, format)
            is DatasetData.Phenotypes, is DatasetData.Kinship, is DatasetData.GenotypePhenotype ->
                phenotypeFileName(dataset.name)
        }
        export?.cancel()
        export = scope.launch(start = CoroutineStart.UNDISPATCHED) {
            saving(fileName) {
                results.save(fileName) { sink ->
                    when (data) {
                        is DatasetData.Phenotypes -> writePhenotype(data.table, sink)
                        is DatasetData.Genotypes -> writeGenotype(data.table, format, sink)
                        is DatasetData.Kinship -> sink.appendText { data.matrix.writeDelimited(it) }
                        is DatasetData.GenotypePhenotype -> writePhenotype(data.data.phenotype, sink)
                    }
                }
            }
        }
    }

    /** Reports a failed save without turning a cancelled dialog into one. */
    private suspend fun saving(fileName: String, save: suspend () -> Boolean) {
        try {
            save()
        } catch (failure: CancellationException) {
            throw failure
        } catch (failure: Exception) {
            mutate { copy(activity = Activity.Failed(fileName, failure.message ?: failure.toString())) }
        }
    }

    /**
     * Pushes the reader's reports into [Activity.Loading], ignoring them once the load has moved on.
     *
     * The [yield] after the state change is what makes the banner visible on the browser's one thread: the reader
     * suspends here (ADR-0019), Compose gets the thread, draws the new progress, and hands it back. [runProgress]
     * does the same for an analysis. `LocalEngine` yields before it forwards the report, which checks cancellation
     * but returns to the kernel in the same turn as the banner update, so the paint needs this second yield.
     */
    private fun loadProgress() = ProgressReporter { progress ->
        mutate { (activity as? Activity.Loading)?.let { copy(activity = it.copy(progress = progress)) } ?: this }
        yield()
    }

    /**
     * The region read's reports. [yieldToEventLoop] is a timer on wasm, because a [yield] there never paints and
     * Cancel would not get a click (tassel-6#70).
     */
    private fun regionProgress() = ProgressReporter { progress ->
        mutate { (activity as? Activity.Loading)?.let { copy(activity = it.copy(progress = progress)) } ?: this }
        yieldToEventLoop()
    }

    /**
     * Pushes the operation's reports into [Activity.Running], ignoring them once the run has moved on.
     * [yieldToEventLoop] is what lets that update reach the screen before the next slice of the analysis.
     */
    private fun runProgress() = ProgressReporter { progress ->
        mutate { (activity as? Activity.Running)?.let { copy(activity = it.copy(progress = progress)) } ?: this }
        yieldToEventLoop()
    }

    /** Replaces the state with the result of [change] applied to it, with the old state as the receiver. */
    private inline fun mutate(change: AppState.() -> AppState) {
        mutableState.value = mutableState.value.change()
    }
}

/**
 * What a file dialog or the tutorial handed over. [kinds] is null when [files] still have to be sniffed to tell a
 * genotype from a phenotype or a matrix, and what each of [files] holds when the caller already knows.
 */
private class Picked(val files: List<GenotypeFile>, val kinds: List<FileContent>? = null)

/** `mdp_genotype.kinship`, the stem `tassel-cli`'s `--output` would be given for the same run. */
internal fun baseName(datasetName: String, operationId: String): String =
    datasetName.substringBefore('.').ifEmpty { "result" } + "." + operationId
