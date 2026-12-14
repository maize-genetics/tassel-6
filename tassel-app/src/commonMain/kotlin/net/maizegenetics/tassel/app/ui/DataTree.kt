package net.maizegenetics.tassel.app.ui

import androidx.compose.foundation.layout.Arrangement
import androidx.compose.foundation.layout.Column
import androidx.compose.foundation.layout.PaddingValues
import androidx.compose.foundation.layout.fillMaxSize
import androidx.compose.foundation.layout.fillMaxWidth
import androidx.compose.foundation.layout.padding
import androidx.compose.foundation.lazy.LazyColumn
import androidx.compose.material3.Button
import androidx.compose.material3.Checkbox
import androidx.compose.material3.DropdownMenu
import androidx.compose.material3.DropdownMenuItem
import androidx.compose.material3.HorizontalDivider
import androidx.compose.material3.MaterialTheme
import androidx.compose.material3.NavigationDrawerItem
import androidx.compose.material3.OutlinedButton
import androidx.compose.material3.Text
import androidx.compose.material3.TextButton
import androidx.compose.runtime.Composable
import androidx.compose.runtime.getValue
import androidx.compose.runtime.mutableStateOf
import androidx.compose.runtime.remember
import androidx.compose.runtime.setValue
import androidx.compose.ui.Modifier
import androidx.compose.ui.text.style.TextOverflow
import androidx.compose.ui.unit.dp
import net.maizegenetics.tassel.app.export.GenotypeExportFormat
import net.maizegenetics.tassel.app.state.AppEvent
import net.maizegenetics.tassel.app.state.AppState
import net.maizegenetics.tassel.app.state.Dataset
import net.maizegenetics.tassel.app.state.Showing

/** How far a result row is indented under the dataset it belongs to. */
private val RESULT_INDENT = 16.dp

/**
 * The data tree: the datasets of this session with their results under them, the buttons that add to it, and the
 * analyses that can be run on whatever is selected.
 *
 * The analysis list is generated from [AppState.operations], which is whatever the engine says it can run, so an
 * operation added to `TasselOperations.registry` appears here with no change to this file (ADR-0002).
 */
@Composable
fun DataTree(state: AppState, onEvent: (AppEvent) -> Unit, modifier: Modifier = Modifier) {
    Column(modifier = modifier.fillMaxSize().padding(12.dp), verticalArrangement = Arrangement.spacedBy(8.dp)) {
        Text("Data", style = MaterialTheme.typography.titleMedium)
        Button(
            onClick = { onEvent(AppEvent.OpenTutorial) },
            enabled = !state.busy,
            modifier = Modifier.fillMaxWidth(),
        ) {
            Text("Load tutorial dataset")
        }
        OutlinedButton(
            onClick = { onEvent(AppEvent.OpenFile) },
            enabled = !state.busy,
            modifier = Modifier.fillMaxWidth(),
        ) {
            Text("Open file...")
        }
        HorizontalDivider()
        if (state.datasets.isEmpty()) {
            Text(
                "No datasets yet. Load the tutorial dataset, or open a HapMap, VCF, BCF, or phenotype file.",
                style = MaterialTheme.typography.bodySmall,
                color = MaterialTheme.colorScheme.onSurfaceVariant,
            )
            return@Column
        }
        // A lazy list keeps the composition of a row it removed, for reuse, and that composition keeps whatever the
        // row was given. So no row is given the state or a result, only ids and labels: a closed million-marker result
        // is then free to go (tassel-6#242).
        val showing = state.showing
        val checked = state.checked
        LazyColumn(modifier = Modifier.weight(1f), contentPadding = PaddingValues(vertical = 4.dp)) {
            for (dataset in state.datasets) {
                item(key = dataset.id) { DatasetRow(dataset, showing, dataset.id in checked, onEvent) }
                for (result in state.resultsOf(dataset.id)) {
                    val id = result.id
                    val operation = result.operationId
                    item(key = id) { ResultRow(id, operation, showing, onEvent) }
                }
            }
        }
        AnalysisButtons(state, onEvent)
    }
}

@Composable
private fun DatasetRow(dataset: Dataset, showing: Showing, checked: Boolean, onEvent: (AppEvent) -> Unit) {
    var exportMenu by remember { mutableStateOf(false) }
    NavigationDrawerItem(
        selected = showing == Showing.Dataset(dataset.id),
        onClick = { onEvent(AppEvent.Select(dataset.id)) },
        icon = {
            // Ticking two or more datasets is how a join is offered (ADR-0024); the order ticked is the order joined.
            Checkbox(checked = checked, onCheckedChange = { onEvent(AppEvent.ToggleChecked(dataset.id)) })
        },
        label = {
            Column {
                Text(
                    dataset.name,
                    style = MaterialTheme.typography.bodyMedium,
                    maxLines = 1,
                    overflow = TextOverflow.Ellipsis,
                )
                Text(dataset.dimensions, style = MaterialTheme.typography.bodySmall)
            }
        },
        badge = {
            Column {
                if (dataset.genotypes == null) {
                    // One format, so no menu: a phenotype or a joined genotype and phenotype is written as
                    // `<Phenotype>` text, and a kinship as TASSEL's square-matrix text.
                    TextButton(onClick = { onEvent(AppEvent.ExportDataset(dataset.id)) }) { Text("Export") }
                } else {
                    TextButton(onClick = { exportMenu = true }) { Text("Export") }
                    DropdownMenu(expanded = exportMenu, onDismissRequest = { exportMenu = false }) {
                        GenotypeExportFormat.entries.forEach { format ->
                            DropdownMenuItem(
                                text = { Text(format.label) },
                                onClick = {
                                    exportMenu = false
                                    onEvent(AppEvent.ExportDataset(dataset.id, format))
                                },
                            )
                        }
                    }
                }
                TextButton(onClick = { onEvent(AppEvent.Close(dataset.id)) }) { Text("Close") }
            }
        },
    )
}

/** The row of the result [id], labelled with the [operation] that made it. */
@Composable
private fun ResultRow(id: Long, operation: String, showing: Showing, onEvent: (AppEvent) -> Unit) {
    NavigationDrawerItem(
        selected = (showing as? Showing.Result)?.id == id,
        onClick = { onEvent(AppEvent.SelectResult(id)) },
        label = { Text(operation, style = MaterialTheme.typography.bodySmall, maxLines = 1) },
        badge = { TextButton(onClick = { onEvent(AppEvent.CloseResult(id)) }) { Text("Close") } },
        modifier = Modifier.padding(start = RESULT_INDENT),
    )
}

/**
 * One button per operation that can run on the selection: the operations whose input type is the selected dataset's,
 * or the `DataSet` operations when two or more are ticked. Nothing else is shown, so a phenotype never offers PCA.
 */
@Composable
private fun AnalysisButtons(state: AppState, onEvent: (AppEvent) -> Unit) {
    HorizontalDivider()
    Text("Analyze", style = MaterialTheme.typography.titleMedium)
    val available = state.availableOperations
    if (available.isEmpty()) {
        Text(
            if (state.selection.isEmpty()) "Select a dataset." else "Nothing to run on this selection.",
            style = MaterialTheme.typography.bodySmall,
            color = MaterialTheme.colorScheme.onSurfaceVariant,
        )
    }
    for (operation in available) {
        OutlinedButton(
            onClick = { onEvent(AppEvent.ShowForm(operation.id)) },
            enabled = !state.busy,
            modifier = Modifier.fillMaxWidth(),
        ) {
            Text(operation.id, maxLines = 1, overflow = TextOverflow.Ellipsis)
        }
    }
}
