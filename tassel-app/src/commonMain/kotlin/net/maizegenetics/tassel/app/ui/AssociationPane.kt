package net.maizegenetics.tassel.app.ui

import androidx.compose.foundation.layout.Arrangement
import androidx.compose.foundation.layout.Box
import androidx.compose.foundation.layout.Column
import androidx.compose.foundation.layout.Row
import androidx.compose.foundation.layout.fillMaxHeight
import androidx.compose.foundation.layout.fillMaxSize
import androidx.compose.foundation.layout.fillMaxWidth
import androidx.compose.foundation.layout.padding
import androidx.compose.material3.DropdownMenu
import androidx.compose.material3.DropdownMenuItem
import androidx.compose.material3.MaterialTheme
import androidx.compose.material3.OutlinedButton
import androidx.compose.material3.Text
import androidx.compose.material3.TextButton
import androidx.compose.runtime.Composable
import androidx.compose.runtime.getValue
import androidx.compose.runtime.mutableIntStateOf
import androidx.compose.runtime.mutableStateOf
import androidx.compose.runtime.produceState
import androidx.compose.runtime.remember
import androidx.compose.runtime.setValue
import androidx.compose.ui.Alignment
import androidx.compose.ui.Modifier
import androidx.compose.ui.unit.dp
import net.maizegenetics.tassel.app.analysis.AssociationPlots
import net.maizegenetics.tassel.app.chart.BONFERRONI_ALPHA
import net.maizegenetics.tassel.app.chart.ManhattanPlot
import net.maizegenetics.tassel.app.chart.PlotKind
import net.maizegenetics.tassel.app.chart.QqPlot
import net.maizegenetics.tassel.app.chart.TraitPoints
import net.maizegenetics.tassel.app.chart.bonferroniLine
import net.maizegenetics.tassel.app.chart.decimals
import net.maizegenetics.tassel.app.chart.grouped
import net.maizegenetics.tassel.app.chart.keptOnlyMessage
import net.maizegenetics.tassel.app.chart.lambdaLabel
import net.maizegenetics.tassel.app.chart.scientific
import net.maizegenetics.tassel.app.state.AppEvent
import net.maizegenetics.tassel.app.theme.PlotColors
import net.maizegenetics.tassel.app.yieldToEventLoop
import net.maizegenetics.tassel.association.AssociationPlotPoints

/** How much wider the Manhattan plot is than the QQ plot beside it. */
private const val MANHATTAN_WEIGHT = 2.6f

/**
 * An association result's Manhattan and QQ plots side by side, for one trait at a time (tassel-6#202): a trait menu
 * when the run had more than one, the marker count and Bonferroni threshold, lambda GC under the QQ plot, and a
 * button to save each plot as SVG. lambda GC is the run's own over every tested marker when the core has it
 * (tassel-6#207), so a run that kept only `p <= maxP` still shows it where the QQ plot would be.
 *
 * The points are read from the result after the first frame, so opening the tab shows the table and a placeholder
 * at once rather than waiting on the read.
 */
@Composable
internal fun AssociationPane(plots: AssociationPlots, onEvent: (AppEvent) -> Unit, modifier: Modifier = Modifier) {
    val traits by produceState<List<AssociationPlotPoints>?>(null, plots) {
        yieldToEventLoop()
        value = plots.traits()
    }
    var selected by remember(plots) { mutableIntStateOf(0) }
    val colors = PlotColors.of(MaterialTheme.colorScheme)
    val all = traits
    val points = remember(all, selected) { all?.getOrNull(selected)?.let(TraitPoints::of) }
    Column(modifier = modifier) {
        Row(
            modifier = Modifier.fillMaxWidth(),
            verticalAlignment = Alignment.CenterVertically,
            horizontalArrangement = Arrangement.spacedBy(12.dp),
        ) {
            if (all != null && all.size > 1) {
                TraitMenu(all.map { it.trait }, selected) { selected = it }
            } else if (points != null) {
                Text(points.trait, style = MaterialTheme.typography.titleSmall)
            }
            Text(
                if (points == null) "Reading the result…" else caption(points),
                style = MaterialTheme.typography.bodySmall,
                color = MaterialTheme.colorScheme.onSurfaceVariant,
                modifier = Modifier.weight(1f),
            )
            OutlinedButton(
                onClick = { onEvent(AppEvent.ExportPlot(PlotKind.Manhattan, selected)) },
                enabled = points != null && points.size > 0,
            ) { Text("Manhattan SVG") }
            OutlinedButton(
                onClick = { onEvent(AppEvent.ExportPlot(PlotKind.QQ, selected)) },
                enabled = points != null && points.size > 0 && points.complete,
            ) { Text("QQ SVG") }
        }
        Row(
            modifier = Modifier.weight(1f).fillMaxWidth(),
            horizontalArrangement = Arrangement.spacedBy(12.dp),
        ) {
            val plotModifier = Modifier.fillMaxHeight()
            when {
                points == null -> Unit
                points.size == 0 && points.complete -> Message("No marker was tested for ${points.trait}.")
                points.size == 0 -> Message(keptOnlyMessage(points))
                else -> {
                    ManhattanPlot(points, colors, plotModifier.weight(MANHATTAN_WEIGHT))
                    Column(plotModifier.weight(1f)) {
                        if (points.complete) {
                            QqPlot(points, colors, Modifier.weight(1f).fillMaxWidth())
                            lambdaLabel(points)?.let { lambda ->
                                Text(
                                    lambda,
                                    style = MaterialTheme.typography.labelMedium,
                                    modifier = Modifier.padding(start = 52.dp),
                                )
                            }
                        } else {
                            Message(keptOnlyMessage(points))
                        }
                    }
                }
            }
        }
    }
}

/** `3,093 markers · Bonferroni p = 1.6e-5`, or what is missing when the run kept only its smallest p. */
private fun caption(points: TraitPoints): String {
    val markers = "${grouped(points.size.toLong())} markers"
    return when {
        points.size == 0 -> markers
        !points.complete -> "$markers with p ≤ ${scientific(points.maxP)}; no Bonferroni line without every test"
        else -> {
            val line = bonferroniLine(points.size)
            "$markers · Bonferroni p = ${scientific(BONFERRONI_ALPHA / points.size)} (-log10 p ${decimals(line, 2)})"
        }
    }
}

@Composable
private fun TraitMenu(traits: List<String>, selected: Int, onSelect: (Int) -> Unit) {
    var open by remember { mutableStateOf(false) }
    Box {
        TextButton(onClick = { open = true }) { Text("Trait: ${traits[selected]} ▾") }
        DropdownMenu(expanded = open, onDismissRequest = { open = false }) {
            traits.forEachIndexed { index, trait ->
                DropdownMenuItem(
                    text = { Text(trait) },
                    onClick = {
                        open = false
                        onSelect(index)
                    },
                )
            }
        }
    }
}

@Composable
private fun Message(text: String) {
    Box(modifier = Modifier.fillMaxSize().padding(12.dp), contentAlignment = Alignment.Center) {
        Text(text, style = MaterialTheme.typography.bodySmall, color = MaterialTheme.colorScheme.onSurfaceVariant)
    }
}
