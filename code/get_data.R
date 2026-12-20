library(tidyverse)
library(rvest)

dir.create(
  "data/raw",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "data/processed",
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  "figures",
  recursive = TRUE,
  showWarnings = FALSE
)

start_date <- as.Date("1985-01-01")
end_date <- as.Date("2025-09-01")

expected_dates <- seq.Date(
  start_date,
  end_date,
  by = "month"
)

indpro_url <- "https://www.federalreserve.gov/releases/g17/Current/ipdisk/ip_sa.txt"

message("Scraping Industrial Production...")

indpro_lines <- read_lines(indpro_url)

indpro_lines <- indpro_lines %>%
  str_subset('^\\s*"B50001"\\s+\\d{4}\\s+')

if (length(indpro_lines) == 0) {
  stop("Industrial production data not found.")
}

indpro_raw <- read.table(
  text = indpro_lines,
  header = FALSE,
  fill = TRUE,
  col.names = c(
    "series",
    "year",
    month.abb
  )
)

indpro <- indpro_raw %>%
  pivot_longer(
    cols = all_of(month.abb),
    names_to = "month",
    values_to = "indpro"
  ) %>%
  mutate(
    month = match(month, month.abb),
    date = as.Date(
      sprintf(
        "%04d-%02d-01",
        year,
        month
      )
    ),
    indpro = as.numeric(indpro)
  ) %>%
  select(date, indpro) %>%
  arrange(date)

write_csv(
  indpro,
  "data/raw/INDPRO.csv"
)

indpro <- indpro %>%
  filter(
    date >= start_date,
    date <= end_date
  )

cat(
  "INDPRO observations:",
  nrow(indpro),
  "\n"
)

print(head(indpro))
print(tail(indpro))

Sys.sleep(3)

scrape_fred <- function(series_id, variable_name) {
  
  url <- paste0(
    "https://fred.stlouisfed.org/data/",
    series_id
  )
  
  message("Scraping ", series_id, "...")
  
  page <- read_html(url)
  
  tables <- page %>%
    html_elements("table") %>%
    html_table(
      header = FALSE,
      convert = FALSE
    )
  
  tables <- tables[
    vapply(tables, ncol, integer(1)) == 2
  ]
  
  if (length(tables) == 0) {
    stop("No data table found for ", series_id)
  }
  
  data <- map_dfr(
    tables,
    function(tbl) {
      
      names(tbl) <- c("date", "value")
      
      tbl %>%
        mutate(
          date = str_trim(date),
          value = str_trim(value)
        ) %>%
        filter(
          str_detect(
            date,
            "^\\d{4}-\\d{2}-\\d{2}$"
          )
        )
    }
  ) %>%
    mutate(
      date = as.Date(date),
      value = parse_number(
        value,
        na = c("", ".", "NA")
      )
    ) %>%
    distinct() %>%
    arrange(date)
  
  if (nrow(data) == 0) {
    stop("No observations found for ", series_id)
  }
  
  names(data)[2] <- variable_name
  
  write_csv(
    data,
    file.path(
      "data/raw",
      paste0(series_id, ".csv")
    )
  )
  
  data <- data %>%
    filter(
      date >= start_date,
      date <= end_date
    )
  
  cat(
    series_id,
    "observations:",
    nrow(data),
    "\n"
  )
  
  return(data)
}

cpi <- scrape_fred(
  "CPIAUCSL",
  "cpi"
)

print(head(cpi))
print(tail(cpi))

Sys.sleep(3)

fedfunds <- scrape_fred(
  "FEDFUNDS",
  "fedfunds"
)

print(head(fedfunds))
print(tail(fedfunds))

check_data <- function(data, variable_name) {
  
  cat(
    "\nVariable:",
    variable_name,
    "\n"
  )
  
  cat(
    "Observations:",
    nrow(data),
    "\n"
  )
  
  cat(
    "Start date:",
    as.character(min(data$date)),
    "\n"
  )
  
  cat(
    "End date:",
    as.character(max(data$date)),
    "\n"
  )
  
  cat(
    "Missing values:",
    sum(is.na(data)),
    "\n"
  )
  
  cat(
    "Duplicate dates:",
    sum(duplicated(data$date)),
    "\n"
  )
  
  missing_dates <- expected_dates[
    !expected_dates %in% data$date
  ]
  
  if (length(missing_dates) > 0) {
    
    print(head(missing_dates, 20))
    
    stop(
      "Missing monthly observations for ",
      variable_name
    )
  }
  
  if (anyNA(data)) {
    stop("Missing values found in ", variable_name)
  }
  
  if (anyDuplicated(data$date) > 0) {
    stop("Duplicate dates found in ", variable_name)
  }
  
  return(TRUE)
}

check_data(indpro, "INDPRO")
check_data(cpi, "CPIAUCSL")
check_data(fedfunds, "FEDFUNDS")

macro_raw <- indpro %>%
  inner_join(
    cpi,
    by = "date"
  ) %>%
  inner_join(
    fedfunds,
    by = "date"
  ) %>%
  arrange(date)

print(head(macro_raw))

print(tail(macro_raw))

print(summary(macro_raw))

write_csv(
  macro_raw,
  "data/raw/macro_raw.csv"
)

macro_var <- macro_raw %>%
  mutate(
    log_indpro = 100 * log(indpro),
    log_cpi = 100 * log(cpi),
    policy_rate = fedfunds
  ) %>%
  select(
    date,
    log_indpro,
    log_cpi,
    policy_rate
  )

cat(
  "\n========================================\n"
)

cat(
  "FINAL DATA SUMMARY\n"
)

cat(
  "========================================\n"
)

cat(
  "Observations:",
  nrow(macro_var),
  "\n"
)

cat(
  "Start date:",
  as.character(min(macro_var$date)),
  "\n"
)

cat(
  "End date:",
  as.character(max(macro_var$date)),
  "\n"
)

cat(
  "Missing values:",
  sum(is.na(macro_var)),
  "\n"
)

cat(
  "Duplicate dates:",
  sum(duplicated(macro_var$date)),
  "\n"
)

print(head(macro_var))

print(tail(macro_var))

print(summary(macro_var))

stopifnot(
  nrow(macro_var) == 489,
  identical(macro_var$date, expected_dates),
  !anyNA(macro_var),
  all(is.finite(as.matrix(macro_var[, -1])))
)

write_csv(
  macro_var,
  "data/processed/svar_data.csv"
)

plot_data <- macro_var %>%
  pivot_longer(
    cols = -date,
    names_to = "variable",
    values_to = "value"
  ) %>%
  mutate(
    variable = factor(
      variable,
      levels = c(
        "log_indpro",
        "log_cpi",
        "policy_rate"
      ),
      labels = c(
        "Industrial Production (100 × Log)",
        "Consumer Price Index (100 × Log)",
        "Federal Funds Rate (%)"
      )
    )
  )

p1 <- ggplot(
  plot_data,
  aes(
    x = date,
    y = value
  )
) +
  geom_line(
    color = "#1F4E79",
    linewidth = 0.7
  ) +
  facet_wrap(
    ~ variable,
    scales = "free_y",
    ncol = 1
  ) +
  scale_x_date(
    date_breaks = "5 years",
    date_labels = "%Y"
  ) +
  labs(
    title = "U.S. Macroeconomic Indicators",
    subtitle = "Monthly observations, January 1985 – September 2025",
    x = NULL,
    y = NULL,
    caption = "Source: Federal Reserve Board and FRED"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 18
    ),
    plot.subtitle = element_text(
      size = 12,
      color = "gray40"
    ),
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.caption = element_text(
      color = "gray40",
      size = 10
    ),
    plot.margin = margin(15, 20, 15, 15)
  )

print(p1)

ggsave(
  filename = "figures/macro_time_series.png",
  plot = p1,
  width = 11,
  height = 9,
  dpi = 300,
  bg = "white"
)

cat(
  "\n========================================\n"
)

cat(
  "DATA PREPARATION COMPLETE\n"
)

cat(
  "========================================\n"
)

cat(
  "Raw data saved in data/raw/\n"
)

cat(
  "Processed data saved in data/processed/\n"
)

cat(
  "Figure saved in figures/\n"
)