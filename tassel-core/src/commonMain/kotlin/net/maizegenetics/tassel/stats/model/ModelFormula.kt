package net.maizegenetics.tassel.stats.model

import net.maizegenetics.tassel.phenotype.AttributeType
import net.maizegenetics.tassel.phenotype.FactorAttribute
import net.maizegenetics.tassel.phenotype.NumericAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeAttribute
import net.maizegenetics.tassel.phenotype.PhenotypeTable

/**
 * A model formula that does not parse, or names something the phenotype does not have. The message says what is wrong
 * and where; [column] is the same position as a number, 1-based, and one past the end of [formula] for "the end of the
 * formula".
 */
class ModelFormulaException(val formula: String, val column: Int, message: String) : IllegalArgumentException(message)

/** One right-hand-side term of a [ModelFormula], before a phenotype says what kind of term it is. */
sealed class FormulaTerm {
    /** Where the term starts in the formula, 1-based. */
    abstract val column: Int

    /** An attribute named in the formula: a covariate if it is numeric, a factor if it is categorical. */
    data class Attribute(val name: String, override val column: Int) : FormulaTerm()

    /** `Marker`, the genotype marker under test ([ModelTerm.MarkerTerm]). */
    data class Marker(override val column: Int) : FormulaTerm()
}

/**
 * A model written in R's formula notation, such as `Height ~ Marker + PC1 + PC2 + Env`: an optional front end for a
 * [ModelSpec] (ADR-0025). [parse] reads the text, and [toModelSpec] asks a phenotype what each name is.
 *
 * The notation is a small part of R's:
 * - The trait, `~`, then terms joined by `+`. A model has one trait.
 * - A term is an attribute name, or `Marker` for the marker under test. A numeric attribute becomes a
 *   [ModelTerm.Covariate] and a factor attribute a [ModelTerm.Factor] with [Contrast.treatment], TASSEL 5's coding.
 * - The intercept is in the model unless `-1` or `0` removes it; `1` states it. It is always the first term.
 * - A name that is not a plain word, or is `Marker`, `0`, or `1` meant as an attribute, is quoted with backticks or
 *   double quotes, as in `` `plant height` `` or `"Marker"`; a backslash quotes the next character.
 * - Interactions (`A:B`, `A*B`) are recognized and refused: the model layer has no interaction term yet.
 *
 * Every error names the column it is at and, for a name, the name.
 */
class ModelFormula private constructor(
    /** The text the formula was parsed from. */
    val text: String,
    /** The trait. */
    val response: String,
    /** Where [response] starts, 1-based. */
    val responseColumn: Int,
    /** The terms after `~` in order, without the intercept. */
    val terms: List<FormulaTerm>,
    /** Whether the model has an intercept: `true` unless `-1` or `0` removes it. */
    val intercept: Boolean,
    /** Where `1`, `0`, or `-1` sets the intercept, 1-based; `null` when the formula leaves it implicit. */
    val interceptColumn: Int?,
) {
    /** Whether the formula includes `Marker`. */
    val hasMarker: Boolean get() = terms.any { it is FormulaTerm.Marker }

    /**
     * The [ModelSpec] this formula means for [phenotype]: the intercept first (unless removed), then the terms in
     * formula order, each numeric attribute a covariate and each factor attribute a treatment-coded factor.
     *
     * @throws ModelFormulaException if the trait is not a numeric attribute of [phenotype], or a term is not a numeric
     *   or factor attribute of it. The message names the attribute, its column, and the attributes that would do.
     */
    fun toModelSpec(phenotype: PhenotypeTable): ModelSpec {
        val numeric = phenotype.attributes.filterIsInstance<NumericAttribute>().map { it.name }
        val categorical = phenotype.attributes.filterIsInstance<FactorAttribute>().map { it.name }
        val where = "at column $responseColumn"
        when (val trait = phenotype.attributeOrNull(response)) {
            is NumericAttribute -> {}
            null -> fail(
                responseColumn,
                "The trait '$response' $where is not an attribute of '${phenotype.name}'; " +
                    listing(numeric, "numeric") + suggestion(response, phenotype),
            )
            else -> fail(responseColumn, "The trait '$response' $where must be numeric, not ${trait.type}")
        }
        val modelTerms = ArrayList<ModelTerm>(terms.size + 1)
        if (intercept) modelTerms += ModelTerm.Intercept
        for (term in terms) {
            if (term is FormulaTerm.Marker) {
                modelTerms += ModelTerm.MarkerTerm()
                continue
            }
            val name = (term as FormulaTerm.Attribute).name
            modelTerms += when (val attribute = phenotype.attributeOrNull(name)) {
                is NumericAttribute -> ModelTerm.Covariate(name)
                is FactorAttribute -> ModelTerm.Factor(name, Contrast.treatment)
                null -> fail(
                    term.column,
                    "'$name' at column ${term.column} is not an attribute of '${phenotype.name}'; " +
                        listing(numeric - response, "numeric") + ", and " + listing(categorical, "factor") +
                        suggestion(name, phenotype),
                )
                else -> fail(
                    term.column,
                    "'$name' at column ${term.column} is the ${attribute.type} attribute of '${phenotype.name}', " +
                        "which cannot be a term",
                )
            }
        }
        return ModelSpec(response, modelTerms)
    }

    override fun toString(): String = "ModelFormula($text)"

    private fun fail(column: Int, message: String): Nothing = throw ModelFormulaException(text, column, message)

    companion object {
        /** The word for the marker term, [ModelTerm.MarkerTerm]'s default label. */
        const val MARKER: String = "Marker"

        /**
         * Parses [text]. Only the notation is checked here; [toModelSpec] checks the names against a phenotype.
         *
         * @throws ModelFormulaException for text that is not a formula of one trait and terms, a repeated term, a term
         *   that is also the trait, an interaction, or a removed term other than the intercept.
         */
        fun parse(text: String): ModelFormula = Parser(text).formula()

        /**
         * [spec] as formula text that [parse] reads back to it: the trait, `~`, and the terms, with the intercept
         * implicit when it comes first and `- 1` at the end when there is none. Names that are not plain words are
         * quoted with backticks.
         *
         * @throws IllegalArgumentException for a spec a formula cannot express: an intercept that is not the first
         *   term, a sum-coded factor, a random effect, or a marker term with a label other than [MARKER].
         */
        fun format(spec: ModelSpec): String {
            val intercept = spec.terms.indexOf(ModelTerm.Intercept)
            require(intercept <= 0) {
                "A formula puts the intercept first; this model has it as term ${intercept + 1} of ${spec.terms.size}"
            }
            val parts = spec.terms.filter { it != ModelTerm.Intercept }.map { term ->
                when (term) {
                    ModelTerm.Intercept -> error("unreachable")
                    is ModelTerm.Covariate -> formatName(term.name)
                    is ModelTerm.Factor -> {
                        require(term.contrast == Contrast.treatment) {
                            "A formula codes factors by treatment contrasts; '${term.name}' uses ${term.contrast}"
                        }
                        formatName(term.name)
                    }
                    is ModelTerm.MarkerTerm -> {
                        require(term.name == MARKER) { "A formula's marker term is $MARKER, not '${term.name}'" }
                        MARKER
                    }
                    is ModelTerm.RandomEffect ->
                        throw IllegalArgumentException("A formula cannot express the random effect '${term.name}'")
                }
            }
            return buildString {
                append(formatName(spec.response)).append(" ~ ")
                if (parts.isEmpty()) {
                    append('1')
                } else {
                    parts.joinTo(this, " + ")
                    if (intercept < 0) append(" - 1")
                }
            }
        }

        /** [name] as [parse] reads it: as it is if it is a plain word, otherwise quoted with backticks. */
        fun formatName(name: String): String {
            require(name.isNotEmpty()) { "A name cannot be empty" }
            val plain = (name[0].isLetter() || name[0] == '_') && name.all(::isWordChar) && name != MARKER
            if (plain) return name
            return buildString {
                append('`')
                for (char in name) {
                    if (char == '`' || char == '\\') append('\\')
                    append(char)
                }
                append('`')
            }
        }

        internal fun isWordChar(char: Char): Boolean = char.isLetterOrDigit() || char == '_' || char == '.'

        private const val SHAPE = "write the trait, '~', and the terms, as in 'Height ~ Marker + PC1'"
        private const val INTERCEPT_RULE = "1 keeps the intercept, and 0 or -1 removes it"

        private fun PhenotypeTable.attributeOrNull(name: String): PhenotypeAttribute? =
            indexOf(name).takeIf { it >= 0 }?.let { attributes[it] }

        private fun listing(names: List<String>, kind: String): String =
            if (names.isEmpty()) "it has no $kind attribute" else "its $kind attributes are ${names.joinToString(", ")}"

        /** A hint for a name that is wrong only in case, such as `earht` for `EarHT` or `marker` for `Marker`. */
        private fun suggestion(name: String, phenotype: PhenotypeTable): String {
            val near = phenotype.attributes.firstOrNull {
                it.type != AttributeType.taxa && it.name.equals(name, ignoreCase = true)
            }
            return when {
                name.equals(MARKER, ignoreCase = true) -> "; the marker term is written $MARKER"
                near != null -> "; did you mean '${near.name}'?"
                else -> ""
            }
        }
    }

    private class Token(val kind: Kind, val text: String, val index: Int, val end: Int) {
        enum class Kind { Word, Quoted, Operator, End }

        /** A word made of digits and dots, such as `1` or `0.5`: not a name. */
        val isNumber: Boolean
            get() = kind == Kind.Word && text.all { it.isDigit() || it == '.' } && text.any { it.isDigit() }

        val isName: Boolean get() = kind == Kind.Quoted || (kind == Kind.Word && !isNumber && text != MARKER)
        fun isOperator(char: Char): Boolean = kind == Kind.Operator && text[0] == char
    }

    private class Parser(private val text: String) {
        private val tokens = tokenize()
        private var next = 0

        fun formula(): ModelFormula {
            val tildes = tokens.filter { it.isOperator('~') }
            if (tokens.first().kind == Token.Kind.End) fail(0, "The formula is empty; $SHAPE")
            if (tildes.isEmpty()) fail(text.length, "There is no '~' in the formula; $SHAPE")
            if (tildes.size > 1) {
                fail(tildes[1].index, "A formula has one '~', and there is another at column ${tildes[1].index + 1}")
            }
            val response = response()
            take() // the '~'
            val terms = ArrayList<FormulaTerm>()
            val seen = HashMap<String, Int>()
            var intercept = true
            var interceptIndex: Int? = null
            var first = true
            while (true) {
                val sign = peek()
                val minus: Token? = when {
                    sign.isOperator('+') -> {
                        take()
                        null
                    }
                    sign.isOperator('-') -> take()
                    first -> null
                    sign.kind == Token.Kind.End -> break
                    else ->
                        fail(sign.index, "Expected '+' or '-' at column ${sign.index + 1}, found ${describe(sign)}")
                }
                first = false
                val start = peek()
                val term = term(start, minus)
                if (term == null) {
                    // An intercept literal: 1 keeps the intercept, and 0 or -1 removes it.
                    val at = minus?.index ?: start.index
                    if (start.text == "0" && minus != null) {
                        fail(at, "'-0' at column ${at + 1} is not a term: $INTERCEPT_RULE")
                    }
                    interceptIndex?.let {
                        fail(at, "The intercept is set at column ${it + 1} and again at column ${at + 1}")
                    }
                    intercept = start.text == "1" && minus == null
                    interceptIndex = at
                    take()
                    continue
                }
                val label = if (term is FormulaTerm.Attribute) term.name else MARKER
                val earlier = seen.put(label, term.column)
                when {
                    earlier == null -> {}
                    term is FormulaTerm.Attribute && term.name == MARKER && terms.any { it is FormulaTerm.Marker } ->
                        fail(
                            start.index,
                            "The attribute 'Marker' at column ${term.column} has the name of the marker term at " +
                                "column $earlier, and a model cannot have both",
                        )
                    term is FormulaTerm.Marker && terms.any { it is FormulaTerm.Attribute && it.name == MARKER } ->
                        fail(
                            start.index,
                            "$MARKER at column ${term.column} has the name of the attribute 'Marker' at column " +
                                "$earlier, and a model cannot have both",
                        )
                    else -> fail(
                        start.index,
                        "${display(term)} at column ${term.column} is already in the model at column $earlier",
                    )
                }
                if (term is FormulaTerm.Attribute && term.name == response.text) {
                    fail(start.index, "'${term.name}' at column ${term.column} is the trait, and cannot also be a term")
                }
                terms += term
            }
            if (!intercept && terms.isEmpty()) {
                val at = interceptIndex!!
                fail(at, "The model has no terms: the intercept is removed at column ${at + 1}, and nothing is left")
            }
            return ModelFormula(
                text,
                response.text,
                response.index + 1,
                terms,
                intercept,
                interceptIndex?.let { it + 1 },
            )
        }

        private fun response(): Token {
            val lhs = tokens.takeWhile { !it.isOperator('~') }
            val first = lhs.firstOrNull() ?: fail(0, "Expected the trait before '~' at column 1")
            when {
                first.kind == Token.Kind.Word && first.text == MARKER -> fail(
                    first.index,
                    "$MARKER at column ${first.index + 1} is the marker term, which cannot be the trait; quote a " +
                        "trait named Marker, as `Marker`",
                )
                !first.isName ->
                    fail(first.index, "Expected the trait at column ${first.index + 1}, found ${describe(first)}")
            }
            if (lhs.size > 1) {
                val second = lhs.drop(1).firstOrNull { it.isName }
                if (second != null) {
                    fail(
                        second.index,
                        "A model has one trait, and ${describe(second)} at column ${second.index + 1} is a second " +
                            "one before '~'",
                    )
                }
                fail(
                    lhs[1].index,
                    "Expected '~' after the trait at column ${lhs[1].index + 1}, found ${describe(lhs[1])}",
                )
            }
            next = 1
            return first
        }

        /** The term starting at [start], or `null` for an intercept literal (left unconsumed). */
        private fun term(start: Token, minus: Token?): FormulaTerm? {
            when {
                start.kind == Token.Kind.End -> fail(start.index, "Expected a term at the end of the formula")
                start.kind == Token.Kind.Operator ->
                    fail(start.index, "Expected a term at column ${start.index + 1}, found ${describe(start)}")
                start.isNumber && peek(1).let { !it.isOperator(':') && !it.isOperator('*') } -> {
                    if (start.text == "0" || start.text == "1") return null
                    val at = minus?.index ?: start.index
                    val shown = (if (minus != null) "-" else "") + start.text
                    fail(at, "'$shown' at column ${at + 1} is not a term: $INTERCEPT_RULE")
                }
            }
            // A primary, then any interaction operators, which parse and are refused.
            take()
            var end = start.end
            var operator: Token? = null
            while (peek().isOperator(':') || peek().isOperator('*')) {
                val op = take()
                if (operator == null) operator = op
                val factor = peek()
                if (factor.kind != Token.Kind.Word && factor.kind != Token.Kind.Quoted) {
                    fail(
                        factor.index,
                        "Expected a term after '${op.text}' at column ${op.index + 1}, found ${describe(factor)}",
                    )
                }
                take()
                end = factor.end
            }
            if (operator != null) {
                fail(
                    operator.index,
                    "The interaction '${text.substring(start.index, end)}' at column ${operator.index + 1} is not " +
                        "supported yet",
                )
            }
            val term = if (start.kind == Token.Kind.Word && start.text == MARKER) {
                FormulaTerm.Marker(start.index + 1)
            } else {
                FormulaTerm.Attribute(start.text, start.index + 1)
            }
            if (minus != null) {
                fail(
                    minus.index,
                    "'-' at column ${minus.index + 1} removes ${display(term)}, but only the intercept can be " +
                        "removed (-1); leave the term out instead",
                )
            }
            return term
        }

        private fun peek(ahead: Int = 0): Token = tokens[minOf(next + ahead, tokens.size - 1)]

        private fun take(): Token = tokens[next].also { if (next < tokens.size - 1) next++ }

        private fun display(term: FormulaTerm) = when (term) {
            is FormulaTerm.Marker -> MARKER
            is FormulaTerm.Attribute -> "'${term.name}'"
        }

        private fun describe(token: Token): String =
            if (token.kind == Token.Kind.End) "the end of the formula" else "'${token.text}'"

        private fun tokenize(): List<Token> {
            val tokens = ArrayList<Token>()
            var i = 0
            while (i < text.length) {
                val char = text[i]
                when {
                    char.isWhitespace() -> i++
                    char in "~+-:*" -> {
                        tokens += Token(Token.Kind.Operator, char.toString(), i, i + 1)
                        i++
                    }
                    char == '`' || char == '"' -> {
                        val name = StringBuilder()
                        var j = i + 1
                        while (j < text.length && text[j] != char) {
                            if (text[j] == '\\') j++
                            if (j < text.length) name.append(text[j])
                            j++
                        }
                        if (j >= text.length) fail(i, "The name quoted at column ${i + 1} has no closing $char")
                        if (name.isEmpty()) fail(i, "The quoted name at column ${i + 1} is empty")
                        tokens += Token(Token.Kind.Quoted, name.toString(), i, j + 1)
                        i = j + 1
                    }
                    isWordChar(char) -> {
                        var j = i
                        while (j < text.length && isWordChar(text[j])) j++
                        tokens += Token(Token.Kind.Word, text.substring(i, j), i, j)
                        i = j
                    }
                    else -> fail(i, "Unexpected '$char' at column ${i + 1}" + hint(char))
                }
            }
            tokens += Token(Token.Kind.End, "", text.length, text.length)
            return tokens
        }

        private fun hint(char: Char): String = when (char) {
            '(', ')', '|' ->
                "; random effects are not written in a formula (mlm's random effect is its kinship), " +
                    "and terms are not grouped"
            '\'' -> "; quote a name with backticks or double quotes"
            else -> ""
        }

        private fun fail(index: Int, message: String): Nothing = throw ModelFormulaException(text, index + 1, message)
    }
}
