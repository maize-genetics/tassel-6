package net.maizegenetics.tassel.app.ui

import androidx.compose.foundation.layout.Arrangement
import androidx.compose.foundation.layout.Column
import androidx.compose.foundation.layout.Row
import androidx.compose.foundation.layout.fillMaxSize
import androidx.compose.foundation.layout.fillMaxWidth
import androidx.compose.foundation.layout.padding
import androidx.compose.material3.HorizontalDivider
import androidx.compose.material3.MaterialTheme
import androidx.compose.material3.Text
import androidx.compose.runtime.Composable
import androidx.compose.runtime.remember
import androidx.compose.ui.Alignment
import androidx.compose.ui.Modifier
import androidx.compose.ui.unit.dp
import net.maizegenetics.tassel.app.analysis.Chart
import net.maizegenetics.tassel.app.analysis.DistanceMatrixView
import net.maizegenetics.tassel.app.analysis.PhenotypeTableView
import net.maizegenetics.tassel.app.analysis.TableView
import net.maizegenetics.tassel.app.analysis.heatmapOf
import net.maizegenetics.tassel.app.state.Dataset
import net.maizegenetics.tassel.app.state.DatasetData

/**
 * A dataset other than genotypes as a table, with a heatmap above a kinship. It is the same virtualized table a
 * result uses (`.cursor/rules/compose-ui.mdc`), so a 281-row traits file composes only the rows on screen. A joined
 * genotype and phenotype shows its aligned phenotype, one row per observation.
 */
@Composable
fun DatasetPane(dataset: Dataset, modifier: Modifier = Modifier) {
    val data = dataset.data
    val view = remember(data) { viewOf(data) } ?: return
    Column(modifier = modifier.fillMaxSize()) {
        Row(
            modifier = Modifier.fillMaxWidth().padding(horizontal = 12.dp, vertical = 8.dp),
            verticalAlignment = Alignment.CenterVertically,
            horizontalArrangement = Arrangement.spacedBy(12.dp),
        ) {
            Text(dataset.name, style = MaterialTheme.typography.titleSmall)
            Text(
                dataset.dimensions,
                style = MaterialTheme.typography.bodySmall,
                color = MaterialTheme.colorScheme.onSurfaceVariant,
            )
        }
        if (view.charts.isNotEmpty()) {
            ChartsPane(
                view.charts,
                onEvent = {},
                modifier = Modifier.weight(CHART_WEIGHT).fillMaxWidth().padding(12.dp),
            )
            HorizontalDivider()
        }
        ResultTablePane(view.table, modifier = Modifier.weight(1f).fillMaxWidth())
    }
}

private class DatasetView(val table: TableView, val charts: List<Chart> = emptyList())

/** Null for genotypes, which have their own grid. */
private fun viewOf(data: DatasetData): DatasetView? = when (data) {
    is DatasetData.Genotypes -> null
    is DatasetData.Phenotypes -> DatasetView(PhenotypeTableView(data.table))
    is DatasetData.Kinship -> DatasetView(DistanceMatrixView(data.matrix), listOfNotNull(heatmapOf(data.matrix)))
    is DatasetData.GenotypePhenotype -> DatasetView(PhenotypeTableView(data.data.phenotype))
}
