# 01_download_zenodo.R
# Download and extract the Zenodo files.


source("00_config.R")

library(curl)
library(jsonlite)

record_ids <- c(
  "20479866",
  "21223242"
)



# 1. Check a downloaded file using its checksum


check_download <- function(file_path, checksum) {
  
  if (!file.exists(file_path)) {
    return(FALSE)
  }
  
  if (file.info(file_path)$size == 0) {
    return(FALSE)
  }
  
  if (!startsWith(checksum, "md5:")) {
    stop("Unsupported checksum: ", checksum)
  }
  
  expected <- sub("^md5:", "", checksum)
  
  actual <- unname(
    tools::md5sum(file_path)
  )
  
  isTRUE(tolower(actual) == tolower(expected))
}



# 2. Download each record


for (record_id in record_ids) {
  
  message("Reading Zenodo record: ", record_id)
  
  api_url <- paste0(
    "https://zenodo.org/api/records/",
    record_id
  )
  
  handle <- curl::new_handle(
    connecttimeout = 30,
    timeout = 120,
    failonerror = TRUE
  )
  
  response <- curl::curl_fetch_memory(
    api_url,
    handle = handle
  )
  
  metadata <- jsonlite::fromJSON(
    rawToChar(response$content),
    simplifyVector = FALSE
  )
  
  if (length(metadata$files) == 0) {
    stop("No files found in record ", record_id)
  }
  
  record_folder <- file.path(
    cfg$raw_folder,
    paste0("zenodo_", record_id)
  )
  
  dir.create(
    record_folder,
    recursive = TRUE,
    showWarnings = FALSE
  )
  
  for (file_info in metadata$files) {
    
    file_name <- as.character(file_info$key)
    checksum <- as.character(file_info$checksum)
    
    if (
      length(file_name) != 1 ||
      is.na(file_name) ||
      file_name == "" ||
      grepl("[/\\\\]", file_name)
    ) {
      stop("Unexpected Zenodo filename.")
    }
    
    output_file <- file.path(
      record_folder,
      file_name
    )
    
    if (check_download(output_file, checksum)) {
      
      message("Already downloaded: ", file_name)
      
    } else {
      
      download_url <- paste0(
        "https://zenodo.org/api/records/",
        record_id,
        "/files/",
        utils::URLencode(file_name, reserved = TRUE),
        "/content"
      )
      
      temporary_file <- paste0(
        output_file,
        ".part"
      )
      
      # Try downloading up to five times.
      for (attempt in 1:5) {
        
        success <- tryCatch(
          
          {
            curl::curl_download(
              download_url,
              temporary_file,
              mode = "wb",
              handle = curl::new_handle(
                connecttimeout = 30,
                failonerror = TRUE
              )
            )
            
            check_download(
              temporary_file,
              checksum
            )
          },
          
          error = function(e) {
            message(e$message)
            FALSE
          }
        )
        
        if (isTRUE(success)) {
          break
        }
        
        if (attempt == 5) {
          stop("Download failed: ", file_name)
        }
        
        message("Trying again in 10 seconds.")
        Sys.sleep(10)
      }
      
      saved <- file.copy(
        temporary_file,
        output_file,
        overwrite = TRUE
      )
      
      if (!saved) {
        stop("Could not save: ", output_file)
      }
      
      file.remove(temporary_file)
    }
    
    # Extract ZIP files.
    if (tolower(tools::file_ext(file_name)) == "zip") {
      
      contents <- utils::unzip(
        output_file,
        list = TRUE
      )
      
      archive_paths <- gsub(
        "\\\\",
        "/",
        contents$Name
      )
      
      unsafe <- grepl(
        "^/|^[A-Za-z]:|(^|/)\\.\\.(/|$)",
        archive_paths
      )
      
      if (any(unsafe)) {
        stop("Unexpected paths inside ZIP: ", file_name)
      }
      
      extraction_folder <- file.path(
        record_folder,
        tools::file_path_sans_ext(file_name)
      )
      
      utils::unzip(
        output_file,
        exdir = extraction_folder,
        overwrite = FALSE
      )
      
    }
  }
}

message("Download and extraction completed.")